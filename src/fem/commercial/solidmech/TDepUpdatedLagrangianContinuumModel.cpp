/** @file TDepUpdatedLagrangianContinuumModel.cpp
 *  @brief Large strain continuum finite element model (updated
 *         Lagrangian, Hencky strain and Cauchy stress) with a nodal
 *         temperature field from NodeTables.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [30 December 2026] First version, from
 *       TDepSmallStrainContinuumModel. (RB)
 */

/* Include jem and jive headers */

#include <jem/base/Error.h>
#include <jem/base/IllegalInputException.h>
#include <jem/base/rtti.h>
#include <jem/numeric/algebra/LUSolver.h>
#include <jive/model/Actions.h>

/* Include other headers */

#include "fem/commercial/solidmech/CommercialSolidMechModels.h"
#include "fem/commercial/solidmech/TDepUpdatedLagrangianContinuumModel.h"

#include "util/Constants.h"
#include "util/ParallelUtils.h"

//=======================================================================
//   class TDepUpdatedLagrangianContinuumModel
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char*  TDepUpdatedLagrangianContinuumModel::DOF_NAMES[3]         = { "ux", "uy", "uz" };
const char*  TDepUpdatedLagrangianContinuumModel::SHAPE_PROP           = "shape";
const char*  TDepUpdatedLagrangianContinuumModel::MATERIAL_PROP        = "material";
const char*  TDepUpdatedLagrangianContinuumModel::TEMP_TABLE_TIMES     = "tempTableTimes";
const char*  TDepUpdatedLagrangianContinuumModel::TEMP_TABLE_PROP      = "tempTables";

// Voigt component names, indexed by rank (strain uses engineering shear)
const char*  TDepUpdatedLagrangianContinuumModel::STRESS_NAMES[4][6]   =
{
  { "",   "",   "",   "",   "",   ""   },
  { "xx", "",   "",   "",   "",   ""   },
  { "xx", "yy", "zz", "xy", "",   ""   },
  { "xx", "yy", "zz", "xy", "yz", "zx" }
};

//-----------------------------------------------------------------------
//   constructors & destructor
//-----------------------------------------------------------------------


TDepUpdatedLagrangianContinuumModel::TDepUpdatedLagrangianContinuumModel

  (const String&      name,
   const Properties&  conf,
   const Properties&  props,
   const Properties&  globdat) :

    Super(name), axisym_(false), defaultTemp_(0.0)

{
  using jive::util::joinNames;
  using jive::geom::IShapeFactory;

  Properties    myProps = props.getProps(myName_);
  Properties    myConf  = conf .makeProps(myName_);

  const String  context = getContext();

  // Get the element group assigned to this FE model.
  // Extract element set, node set, and rank of the mesh (2D, 3D)

  egroup_ = ElemGroup::get(myConf, myProps, globdat, context);

  elems_  = egroup_.getElements();
  nodes_  = elems_ .getNodes();
  rank_   = nodes_ .rank();

  // Make sure that the number of spatial dimensions (the rank of the
  // mesh) is valid. The rotation of the material frame needs 2D or 3D.

  if (rank_ < 2 || rank_ > 3)
  {
    throw IllegalInputException(
      context,
      String::format(
        "invalid node rank: %d (should be 2 or 3)", rank_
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

  // Get the DOF space, add the displacement DOFs

  dofs_ = XDofSpace::get(nodes_.getData(), globdat);

  dofTypes_.resize(rank_);

  for (int i = 0; i < rank_; i++)
  {
    dofTypes_[i] = dofs_->addType(DOF_NAMES[i]);
  }

  dofs_->addDofs(
    elems_.getUniqueNodesOf(egroup_.getIndices()),
    dofTypes_
  );

  // Create a material model object.

  material_ = newMaterial(rank_, MATERIAL_PROP, myConf, myProps, globdat);
  tdepMat_   = dynamicCast<TDepMaterial>(material_);

  // The material gets the Hencky strain in place of the small strain and
  // returns the Cauchy stress, so only small strain materials are allowed.

  if (material_->getKinematics() != Material::SMALL_STRAIN)
  {
    throw IllegalInputException(
      context,
      "material `" + joinNames(myName_, MATERIAL_PROP) +
      "' works with the Green-Lagrange strain; "
      "TDepUpdatedLagrangianContinuum needs a small strain material "
      "(e.g. TDepHooke), which gets the Hencky strain"
    );
  }

  // Allocate the material points (needed by materials with history)

  material_->allocPoints(shape_->ipointCount() * egroup_.size());

  initializeIPMPMap_();

  // Select the correct functions for computing the B-matrix
  // and the N-matrix.

  getShapeGrads_ = getShapeGradsFunc(rank_);
  getShapeFuncs_ = getShapeFunc(rank_);
}


TDepUpdatedLagrangianContinuumModel::~TDepUpdatedLagrangianContinuumModel()
{}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------


void TDepUpdatedLagrangianContinuumModel::configure

  (const Properties&  props,
   const Properties&  globdat)

{

  Properties  myProps  = props  .findProps(myName_);
  Properties  matProps = myProps.findProps(MATERIAL_PROP);

  material_->configure(matProps, globdat);

  // The volume change needs the strain in all directions

  if (rank_ == 2 && material_->getState() == Material::PlaneStress)
  {
    matProps.propertyError(
      Material::STATE_PROP,
      "TDepUpdatedLagrangianContinuum does not support PLANE_STRESS "
      "(use PLANE_STRAIN, AXISYMMETRIC or a 3D mesh)"
    );
  }

  // Without temperature tables the temperature is the reference
  // temperature of the material: no thermal strain.

  defaultTemp_ = tdepMat_ ? tdepMat_->getRefTemp() : 0.0;

  readTempTables_(myProps, globdat);

  // Axisymmetric analysis follows from the material state (2D only)

  axisym_ = (rank_ == 2 &&
             material_->getState() == Material::AxiSymmetric);

  if (axisym_)
  {
    System::info() << myName_ << " : axisymmetric analysis "
                   << "(x = axis, y = radius, zz = hoop)\n";
  }
}


//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------


void TDepUpdatedLagrangianContinuumModel::getConfig(const Properties& conf,
    const Properties&  globdat)  const
{
  Properties  myConf  = conf  .makeProps(myName_);
  Properties  matConf = myConf.makeProps(MATERIAL_PROP);

  material_->getConfig(matConf, globdat);

  if (tableNames_.size() > 0)
  {
    myConf.set(TEMP_TABLE_TIMES, Vector(tableTimes_.clone()));
    myConf.set(TEMP_TABLE_PROP,  StringVector(tableNames_.clone()));
  }
}


//-----------------------------------------------------------------------
//   takeAction
//-----------------------------------------------------------------------


bool TDepUpdatedLagrangianContinuumModel::takeAction

  (const String&      action,
   const Properties&  params,
   const Properties&  globdat)

{
  using jive::model::Actions;
  using jive::model::ActionParams;
  using jive::model::StateVector;

  // compute the tangent stiffness matrix and internal force vector

  if (action == Actions::GET_MATRIX0)
  {
    Ref<MatrixBuilder>  mbuilder;
    Vector              force;
    Vector              state0;
    Vector              state;
    double              time0(0.0);
    double              time(0.0);

    // Get the matrix builder and the internal force vector.

    params.get(mbuilder, ActionParams::MATRIX0);
    params.get(force,    ActionParams::INT_VECTOR);

    // Get the old step and current displacements.

    StateVector::getOld(state0, dofs_, globdat);
    StateVector::get(state,  dofs_, globdat);

    // Get old time and current time
    globdat.find(time0, Globdat::OLD_TIME);
    globdat.find(time,  Globdat::TIME);

    runOnAll(globdat, [&]()
    {
      getMatrix_(mbuilder, force,
                 state0, state,
                 time0, time);
    });

    return true;
  }

  if (action == Actions::GET_INT_VECTOR)
  {
    Vector              force;
    Vector              state0;
    Vector              state;
    double              time0(0.0);
    double              time(0.0);

    // Get the internal force vector.
    params.get(force,    ActionParams::INT_VECTOR);

    // Get the old step and current displacements.

    StateVector::getOld(state0, dofs_, globdat);
    StateVector::get(state,  dofs_, globdat);

    // Get old time and current time
    globdat.find(time0, Globdat::OLD_TIME);
    globdat.find(time,  Globdat::TIME);

    runOnAll(globdat, [&]()
    {
      getMatrix_(nullptr, force,
                 state0, state,
                 time0, time);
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

  // things to be done when the solution converges, ie the end of
  // a load step

  if (action == Actions::COMMIT)
  {
    material_->commit();

    return true;
  }

  // the step has failed: return to the last committed state

  if (action == Actions::CANCEL)
  {
    material_->cancel();

    return true;
  }

  // used with the StepModule
  // to advance to new load step or resolve with the same load vector

  if (action == Actions::CHECK_COMMIT)
  {
    //checkCommit_ ( params );
    return true;
  }

  // post processing: compute some table for visualize stress,
  // strain, ...

  if (action == Actions::GET_TABLE)
  {
    return getTable_(params, globdat);
  }

  return false;
}


//-----------------------------------------------------------------------
//   getMatrix_
//-----------------------------------------------------------------------


void TDepUpdatedLagrangianContinuumModel::getMatrix_

  (Ref<MatrixBuilder>  mbuilder,
   const Vector&       force,
   const Vector&       state0,
   const Vector&       state,
   const double&       time0,
   const double&       time)

{
  IdxVector   ielems     = egroup_.getIndices();

  const int   ielemCount = ielems.size();
  const int   nodeCount  = shape_->nodeCount();
  const int   ipCount    = shape_->ipointCount();
  const int   strCount   = STRAIN_COUNTS[rank_];
  const int   dispCount  = nodeCount * rank_;

  // shape function gradients in the current configuration

  Cubix       grads(rank_, nodeCount, ipCount);
  Matrix      coords(rank_, nodeCount);

  Matrix      sfuncs     = shape_->getShapeFunctions();

  // old step and current displacements

  Vector      disp0(dispCount);
  Vector      disp(dispCount);

  // material frame: Hencky strain ln U, stress and tangent

  Matrix      stiffHat(strCount, strCount);
  Vector      stressHat(strCount);
  Vector      strain0(strCount);
  Vector      strain(strCount);

  // current configuration: Cauchy stress and consistent tangent

  Matrix      stiff(strCount, strCount);
  Vector      stress(strCount);

  Vector      elemForce(dispCount);
  Matrix      elemMat(dispCount, dispCount);

  Matrix      bd(strCount, dispCount);
  Matrix      bdt        = bd.transpose();

  IdxVector   inodes(nodeCount);
  IdxVector   dispDofs(dispCount);

  Vector      ipWeights(ipCount);
  Vector      radii(ipCount);

  Vector      ndTemp0(nodeCount);
  Vector      ndTemp(nodeCount);

  HenckyKinematics  kin0;
  HenckyKinematics  kin;

  MChain1     mc1;
  MChain3     mc3;

  // Iterate over all elements assigned to this model.

  for (int ie = 0; ie < ielemCount; ie++)
  {
    // Get the global element index.

    const int  ielem = ielems[ie];

    elems_.getElemNodes(inodes,    ielem);
    nodes_.getSomeCoords(coords,   inodes);
    dofs_->getDofIndices(dispDofs, inodes, dofTypes_);

    disp0 = select(state0, dispDofs);
    disp  = select(state,  dispDofs);

    // Gradients and weights in the current configuration

    getCurrentShape_(grads, ipWeights, radii, coords, disp, sfuncs);

    // Get old step and current nodal temperatures

    getNodeTemps_(ndTemp0, inodes, time0);
    getNodeTemps_(ndTemp,  inodes, time);

    elemForce  = 0.0;

    if (mbuilder != nullptr)
    {
      elemMat    = 0.0;
    }

    // Loop on integration points

    for (int ip = 0; ip < ipCount; ip++)
    {
      const int     ipoint = ipMpMap_(ielem, ip);
      const Matrix  grad   = grads(ALL, ALL, ip);
      const Vector  sfunc  = sfuncs(ALL, ip);
      const double  wip    = ipWeights[ip];

      // Hencky strains in the material frame

      getKinematics_(kin0, kin, disp0, disp, grad, sfunc, radii[ip]);

      kin0.getMaterialStrain(strain0);
      kin .getMaterialStrain(strain);

      // Interpolate the temperatures to this integration point

      const double temp0 = dot(sfunc, ndTemp0);
      const double temp  = dot(sfunc, ndTemp);

      // Update the material model, and rotate the stress

      material_->update(stressHat, stiffHat,
                        strain0, strain,
                        time0, time,
                        temp0, temp,
                        ipoint);

      kin.rotateStress(stress, stressHat);

      // B-matrix with the current gradients: d = B du

      getShapeGrads_(bd, grad);

      if (axisym_)
      {
        setHoopRow(bd, sfunc, 1.0 / radii[ip]);
      }

      // compute the stiffness matrix: material part and geometric part

      if (mbuilder != nullptr)
      {
        kin.getSpatialTangent(stiff, stress, stiffHat);

        elemMat    += wip * mc3.matmul(bdt, stiff, bd);

        addGeomNonlinElemMat(elemMat, stress, grad, wip);

        if (axisym_)
        {
          addAxiGeomNonlinElemMat(elemMat, stress[2], sfunc,
                                  radii[ip], wip);
        }
      }

      // compute internal forces

      elemForce  +=  wip * (mc1.matmul(bdt, stress));

    }  // end of loop on integration points

    // Assembly ...

    if (mbuilder != nullptr)
    {
      mbuilder -> addBlock(dispDofs, dispDofs, elemMat);
    }

    select(force, dispDofs)  += elemForce;
  }
}


//-----------------------------------------------------------------------
//   getCurrentShape_
//-----------------------------------------------------------------------


void TDepUpdatedLagrangianContinuumModel::getCurrentShape_

  (const Cubix&   grads,
   Vector&        ipWeights,
   Vector&        radii,
   const Matrix&  coords,
   const Vector&  disp,
   const Matrix&  sfuncs) const

{
  // coords becomes x = X + u

  for (int a = 0; a < (int) coords.size(1); a++)
  {
    for (int i = 0; i < rank_; i++)
    {
      coords(i, a) += disp[a * rank_ + i];
    }
  }

  shape_->getShapeGradients(grads, ipWeights, coords);

  // Axisymmetric: ring weights 2 pi r w (r: current radius)

  if (axisym_)
  {
    getAxiWeights(radii, ipWeights, coords, sfuncs);
  }
}


//-----------------------------------------------------------------------
//   getKinematics_
//-----------------------------------------------------------------------


void TDepUpdatedLagrangianContinuumModel::getKinematics_

  (HenckyKinematics&  kin0,
   HenckyKinematics&  kin,
   const Vector&      disp0,
   const Vector&      disp,
   const Matrix&      grad,
   const Vector&      sfunc,
   const double       radius) const

{
  Matrix  h(rank_, rank_);
  Matrix  f0(rank_, rank_);
  Matrix  f(rank_, rank_);

  // F^-1 = dX/dx = I - du/dx

  getDeformationGradient(h, disp, grad);

  for (int i = 0; i < rank_; i++)
  {
    for (int j = 0; j < rank_; j++)
    {
      f(i, j) = (i == j ? 2.0 : 0.0) - h(i, j);
    }
  }

  double  det;

  if (! jem::numeric::LUSolver::invert(f, det) || ! (det > 0.0))
  {
    throw Exception(JEM_FUNC, "an element is turned inside out");
  }

  // Old step: F0 = I + du0/dx F

  getDeformationGradient(h, disp0, grad);

  for (int i = 0; i < rank_; i++)
  {
    h(i, i) -= 1.0;
  }

  matmul(f0, h, f);

  for (int i = 0; i < rank_; i++)
  {
    f0(i, i) += 1.0;
  }

  // Hoop stretches r / R, with R = r - u_r

  double  ftt0 = 1.0;
  double  ftt  = 1.0;

  if (axisym_)
  {
    const double R = radius - dot(sfunc, disp[slice(1, END, 2)]);

    ftt0 = getHoopStretch(disp0, sfunc, R);
    ftt  = radius / R;
  }

  kin0.setDefGrad(f0, ftt0);
  kin .setDefGrad(f,  ftt);
}


//-----------------------------------------------------------------------
//   getMatrix2_
//-----------------------------------------------------------------------

// compute the mass matrix
// current implementation: consistent mass matrix

void TDepUpdatedLagrangianContinuumModel::getMatrix2_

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

  // The mass does not change: reference volume times the reference
  // density, which is rho(tref) for a TDepMaterial.

  const double rho = material_->getDensity();

  R = 0.0;

  for (int i = 0; i < rank_ ; i++)
  {
    R(i, i) = rho;
  }

  // Iterate over all elements assigned to this model.

  for (int ie = 0; ie < ielemCount; ie++)
  {
    // Get the global element index.

    int  ielem = ielems[ie];

    // Get the element coordinates and DOFs.

    elems_.getElemNodes(inodes, ielem);
    nodes_.getSomeCoords(coords, inodes);
    dofs_->getDofIndices(idofs,  inodes, dofTypes_);

    // Compute the integration weights in the reference configuration.

    shape_->getShapeGradients(grads, ipWeights, coords);

    // Axisymmetric: ring weights 2 pi R w (R: reference radius)

    if (axisym_)
    {
      getAxiWeights(radii, ipWeights, coords, sfuncs);
    }

    // Assemble the element mass matrix.

    elemMat   = 0.0;

    for (int ip = 0; ip < ipCount; ip++)
    {
      // compute matrix of shape function N

      getShapeFuncs_(N, sfuncs(ALL, ip));

      // Add the contribution of this integration point.

      elemMat   += ipWeights[ip] * mc3.matmul(Nt, R, N);
    }

    // Add the element matrix to the global mass matrix.

    mbuilder.addBlock(idofs, idofs, elemMat);

  }
}

//-----------------------------------------------------------------------
//   initializeIPMPMap_
//-----------------------------------------------------------------------


void  TDepUpdatedLagrangianContinuumModel::initializeIPMPMap_()

{
  jive::IdxVector   ielems     = egroup_.getIndices();

  const idx_t   ielemCount = ielems.size();
  const idx_t   ipCount    = shape_->ipointCount();

  idx_t   ipoint     = 0;

  for (int ie = 0; ie < ielemCount; ie++)
  {
    // Get the global element index.

    int  ielem = ielems[ie];

    // loop over integration points

    for (int ip = 0; ip < ipCount; ip++, ipoint++)
    {
      ipMpMap_(ielem, ip) = ipoint;
    }
  }
}


//-----------------------------------------------------------------------
//   getTable_
//-----------------------------------------------------------------------


bool TDepUpdatedLagrangianContinuumModel::getTable_

  (const Properties&  params,
   const Properties&  globdat)

{
  using jive::model::Actions;
  using jive::model::ActionParams;
  using jive::model::StateVector;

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

  if (name == "stress" && onNodes)
  {
    getStress_(*table, weights, globdat);
    return true;
  }

  if (name == "stress" && onElems)
  {
    getElemStress_(*table, weights, globdat);
    return true;
  }

  if (name == "strain" && onNodes)
  {
    getStrain_(*table, weights, globdat);
    return true;
  }

  if (name == "strain" && onElems)
  {
    getElemStrain_(*table, weights, globdat);
    return true;
  }

  if (name == "temperature" && (onNodes || onElems))
  {
    getPostData_(*table, weights, TEMPERATURE, onNodes, globdat);
    return true;
  }

  return false;
}


//-----------------------------------------------------------------------
//   getStress_, getElemStress_, getStrain_, getElemStrain_
//-----------------------------------------------------------------------


void TDepUpdatedLagrangianContinuumModel::getStress_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, CAUCHY_STRESS, true, globdat);
}


void TDepUpdatedLagrangianContinuumModel::getElemStress_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, CAUCHY_STRESS, false, globdat);
}


void TDepUpdatedLagrangianContinuumModel::getStrain_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, HENCKY_STRAIN, true, globdat);
}


void TDepUpdatedLagrangianContinuumModel::getElemStrain_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, HENCKY_STRAIN, false, globdat);
}


//-----------------------------------------------------------------------
//   getPostData_
//-----------------------------------------------------------------------

/** The quantities are evaluated in the integration points.
 *  Nodal output: every integration point value is distributed to the
 *  element nodes with the shape functions as weights (the caller
 *  divides by the accumulated weights -> smoothed nodal field).
 *  Element output: the integration point mean is added with weight 1.
 *
 *  Note: stresses are re-evaluated with material_->update() at the
 *  converged state. This is exact for elastic materials; materials
 *  with history must make update() idempotent for a converged step.
 */

void TDepUpdatedLagrangianContinuumModel::getPostData_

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
  const int   colCount   = (what == TEMPERATURE) ? 1 : strCount;

  Vector      state0;
  Vector      state;
  double      time0(0.0);
  double      time(0.0);

  StateVector::getOld(state0, dofs_, globdat);
  StateVector::get   (state,  dofs_, globdat);

  globdat.find(time0, Globdat::OLD_TIME);
  globdat.find(time,  Globdat::TIME);

  Cubix       grads(rank_, nodeCount, ipCount);
  Matrix      coords(rank_, nodeCount);
  Matrix      sfuncs = shape_->getShapeFunctions();

  Vector      disp0(dispCount);
  Vector      disp(dispCount);
  Matrix      stiffHat(strCount, strCount);
  Vector      stressHat(strCount);
  Vector      strain0(strCount);
  Vector      strain(strCount);

  IdxVector   inodes(nodeCount);
  IdxVector   dispDofs(dispCount);
  Vector      ipWeights(ipCount);
  Vector      radii(ipCount);

  Vector      value(colCount);
  Matrix      ndData(nodeCount, colCount);
  Vector      ndWeights(nodeCount);
  Vector      elData(colCount);

  Vector      ndTemp0(nodeCount);
  Vector      ndTemp(nodeCount);

  HenckyKinematics  kin0;
  HenckyKinematics  kin;

  // Add (or find) the table columns

  IdxVector   jcols(colCount);

  for (int i = 0; i < colCount; i++)
  {
    jcols[i] = table.addColumn(what == TEMPERATURE ? "temp"
                                                   : STRESS_NAMES[rank_][i]);
  }

  for (int ie = 0; ie < ielemCount; ie++)
  {
    const int  ielem = ielems[ie];

    elems_.getElemNodes(inodes,    ielem);
    nodes_.getSomeCoords(coords,   inodes);
    dofs_->getDofIndices(dispDofs, inodes, dofTypes_);

    disp0 = select(state0, dispDofs);
    disp  = select(state,  dispDofs);

    getCurrentShape_(grads, ipWeights, radii, coords, disp, sfuncs);

    getNodeTemps_(ndTemp0, inodes, time0);
    getNodeTemps_(ndTemp,  inodes, time);

    ndData    = 0.0;
    ndWeights = 0.0;
    elData    = 0.0;

    for (int ip = 0; ip < ipCount; ip++)
    {
      const Vector  sfunc = sfuncs(ALL, ip);
      const double  temp0 = dot(sfunc, ndTemp0);
      const double  temp  = dot(sfunc, ndTemp);

      if (what == TEMPERATURE)
      {
        value[0] = temp;
      }
      else
      {
        getKinematics_(kin0, kin, disp0, disp,
                       grads(ALL, ALL, ip), sfunc, radii[ip]);

        if (what == HENCKY_STRAIN)
        {
          kin.getSpatialStrain(value);
        }
        else
        {
          kin0.getMaterialStrain(strain0);
          kin .getMaterialStrain(strain);

          material_->update(stressHat, stiffHat,
                            strain0, strain,
                            time0, time,
                            temp0, temp,
                            ipMpMap_(ielem, ip));

          kin.rotateStress(value, stressHat);
        }
      }

      if (nodal)
      {
        ndData    += matmul(sfunc, value);
        ndWeights += sfunc;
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
//   getIntVars_
//-----------------------------------------------------------------------


void TDepUpdatedLagrangianContinuumModel::getIntVars_

  (XTable&          table,
   const Vector&    weights)
{
  // No table of internal variables.
}

//-----------------------------------------------------------------------
//   checkCommit_
//-----------------------------------------------------------------------

void TDepUpdatedLagrangianContinuumModel::checkCommit_

  (const Properties&  params)

{
  // material -> checkCommit (ipoint) only for damage or plasticity!
  //System::info() << myName_ << " : check commit ... do nothing!\n";
}

//-----------------------------------------------------------------------
//   readTempTables_
//-----------------------------------------------------------------------


void TDepUpdatedLagrangianContinuumModel::readTempTables_

  (const Properties&  myProps,
   const Properties&  globdat)

{
  const String context = getContext();

  tableTimes_.resize(0);
  tableNames_.resize(0);
  nodeTemps_ .resize(0, 0);

  const bool hasTimes = myProps.find(tableTimes_, TEMP_TABLE_TIMES);
  const bool hasNames = myProps.find(tableNames_, TEMP_TABLE_PROP);

  if (! hasNames)
  {
    if (hasTimes)
    {
      myProps.propertyError(
        TEMP_TABLE_TIMES,
        String("given without `") + TEMP_TABLE_PROP + "'"
      );
    }

    return;
  }

  const idx_t ntab = tableNames_.size();

  if (ntab == 0)
  {
    myProps.propertyError(TEMP_TABLE_PROP, "empty list of tables");
  }

  // One time per table; a single table needs no time.

  if (! hasTimes)
  {
    if (ntab > 1)
    {
      myProps.propertyError(
        TEMP_TABLE_PROP,
        String::format("%d tables given without `%s'",
                       ntab, TEMP_TABLE_TIMES)
      );
    }

    tableTimes_.resize(1);
    tableTimes_[0] = 0.0;
  }

  if (tableTimes_.size() != ntab)
  {
    myProps.propertyError(
      TEMP_TABLE_TIMES,
      String::format("%d times given for %d tables",
                     tableTimes_.size(), ntab)
    );
  }

  for (idx_t i = 1; i < ntab; i++)
  {
    if (! (tableTimes_[i] > tableTimes_[i - 1]))
    {
      myProps.propertyError(TEMP_TABLE_TIMES,
                            "times must be strictly increasing");
    }
  }

  // Copy the tables. Every node of the elements of this model must
  // have a value.

  IdxVector inodes = elems_.getUniqueNodesOf(egroup_.getIndices());

  nodeTemps_.resize(nodes_.size(), ntab);
  nodeTemps_ = 0.0;

  for (idx_t it = 0; it < ntab; it++)
  {
    Ref<Table> table = Table::get(tableNames_[it], nodes_.getData(),
                                  globdat, context);

    if (table->columnCount() != 1)
    {
      throw IllegalInputException(
        context,
        String::format("temperature table `%s' has %d columns "
                       "(should be 1)",
                       tableNames_[it], table->columnCount())
      );
    }

    for (idx_t i = 0; i < inodes.size(); i++)
    {
      double value;

      if (! table->findValue(value, inodes[i], 0))
      {
        throw IllegalInputException(
          context,
          String::format("temperature table `%s' has no value for "
                         "node %d",
                         tableNames_[it],
                         nodes_.getNodeID(inodes[i]))
        );
      }

      nodeTemps_(inodes[i], it) = value;
    }
  }

  System::info() << myName_ << " : nodal temperatures from "
                 << ntab << " table(s)\n";

  // Only a TDepMaterial uses the temperature.

  if (! tdepMat_)
  {
    String  type;

    myProps.findProps(MATERIAL_PROP).find(type, "type");

    jem::io::print(System::warn(), context, " : the material `", type,
                   "' does not use the temperature; `", TEMP_TABLE_PROP,
                   "' has no effect\n");
  }
}


//-----------------------------------------------------------------------
//   getNodeTemps_
//-----------------------------------------------------------------------


void TDepUpdatedLagrangianContinuumModel::getNodeTemps_

  (Vector&           temps,
   const IdxVector&  inodes,
   const double      t) const

{
  const idx_t ntab = tableNames_.size();

  // No tables: uniform reference temperature

  if (ntab == 0)
  {
    temps = defaultTemp_;
    return;
  }

  // Constant before the first and after the last time

  if (ntab == 1 || t <= tableTimes_[0])
  {
    temps = select(nodeTemps_(ALL, 0), inodes);
    return;
  }

  if (t >= tableTimes_[ntab - 1])
  {
    temps = select(nodeTemps_(ALL, ntab - 1), inodes);
    return;
  }

  // Linear interpolation between the bracketing tables

  idx_t i = 0;

  while (t >= tableTimes_[i + 1])
  {
    i++;
  }

  const double s = (t - tableTimes_[i]) /
                   (tableTimes_[i + 1] - tableTimes_[i]);

  temps = (1.0 - s) * select(nodeTemps_(ALL, i),     inodes)
          +      s  * select(nodeTemps_(ALL, i + 1), inodes);
}


//=======================================================================
//   related functions
//=======================================================================

//-----------------------------------------------------------------------
//   newTDepUpdatedLagrangianContinuumModel
//-----------------------------------------------------------------------


/// Factory function for the jive ModelFactory.
static Ref<Model>     newTDepUpdatedLagrangianContinuumModel

  (const String&       name,
   const Properties&   conf,
   const Properties&   props,
   const Properties&   globdat)

{
  return newInstance<TDepUpdatedLagrangianContinuumModel> (name, conf, props, globdat);
}


//-----------------------------------------------------------------------
//   declareTDepUpdatedLagrangianContinuumModel
//-----------------------------------------------------------------------


void declareTDepUpdatedLagrangianContinuumModel()
{
  using jive::model::ModelFactory;

  ModelFactory::declare("TDepUpdatedLagrangianContinuum",
                        & newTDepUpdatedLagrangianContinuumModel);
}
