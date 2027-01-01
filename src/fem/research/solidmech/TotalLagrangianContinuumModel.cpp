
/** @file TotalLagrangianContinuumModel.cpp
 *  @brief Large strain (total Lagrangian) continuum model.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 03 December 2026
 *
 *  Updates (when, what and who)
 *     - [03 December 2026] rewritten in the format of
 *       SmallStrainContinuumModel, with getStress_,
 *       getElemStress_, getPK2Stress_, getElemPK2Stress_,
 *       getStrain_ and getElemStrain_. (RB)
 *
 */

/* Include jem and jive headers */

#include <jem/base/Error.h>
#include <jem/base/IllegalInputException.h>
#include <jive/model/Actions.h>

/* Include other headers */

#include "fem/research/solidmech/FalconSolidMechModels.h"
#include "fem/research/solidmech/TotalLagrangianContinuumModel.h"

#include "util/Constants.h"
#include "util/ParallelUtils.h"

//=======================================================================
//   class TotalLagrangianContinuumModel
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char*  TotalLagrangianContinuumModel::TYPE_NAME            = "TotalLagrangianContinuum";
const char*  TotalLagrangianContinuumModel::DOF_NAMES[3]         = { "ux", "uy", "uz" };
const char*  TotalLagrangianContinuumModel::SHAPE_PROP           = "shape";
const char*  TotalLagrangianContinuumModel::MATERIAL_PROP        = "material";

// Voigt component names, indexed by rank (strain uses engineering shear)
const char*  TotalLagrangianContinuumModel::STRESS_NAMES[4][6]   =
{
  { "",   "",   "",   "",   "",   ""   },
  { "xx", "",   "",   "",   "",   ""   },
  { "xx", "yy", "zz", "xy", "",   ""   },
  { "xx", "yy", "zz", "xy", "yz", "zx" }
};

//-----------------------------------------------------------------------
//   constructors & destructor
//-----------------------------------------------------------------------


TotalLagrangianContinuumModel::TotalLagrangianContinuumModel

  (const String&      name,
   const Properties&  conf,
   const Properties&  props,
   const Properties&  globdat) :

    Super(name), axisym_(false)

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
  // mesh) is valid. The nonlinear B-matrix exists for 2D and 3D.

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

  // This model computes Green-Lagrange strains and expects 2nd
  // Piola-Kirchhoff stresses, so only large strain materials are allowed.

  if (material_->getKinematics() != Material::LARGE_STRAIN)
  {
    throw IllegalInputException(
      context,
      "material `" + joinNames(myName_, MATERIAL_PROP) +
      "' is a small strain material; TotalLagrangianContinuum needs a "
      "large strain material (NeoHooke or StVenantKirchhoff)"
    );
  }

  initializeIPMPMap_();

  // Select the correct functions for computing the nonlinear
  // B-matrix and the N-matrix.

  getBMatrixLin_ = getBMatrixLinFunc(rank_);
  getShapeFuncs_ = getShapeFunc(rank_);
}


TotalLagrangianContinuumModel::~TotalLagrangianContinuumModel()
{}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------


void TotalLagrangianContinuumModel::configure

  (const Properties&  props,
   const Properties&  globdat)

{

  Properties  myProps  = props  .findProps(myName_);
  Properties  matProps = myProps.findProps(MATERIAL_PROP);

  material_->configure(matProps, globdat);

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


void TotalLagrangianContinuumModel::getConfig(const Properties& conf,
    const Properties&  globdat)  const
{
  Properties  myConf  = conf  .makeProps(myName_);
  Properties  matConf = myConf.makeProps(MATERIAL_PROP);

  material_->getConfig(matConf, globdat);
}


//-----------------------------------------------------------------------
//   takeAction
//-----------------------------------------------------------------------


bool TotalLagrangianContinuumModel::takeAction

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


void TotalLagrangianContinuumModel::getMatrix_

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

  // number of displacement dofs

  const int   dispCount  = nodeCount * rank_;

  Cubix       grads(rank_, nodeCount, ipCount);
  Matrix      coords(rank_, nodeCount);

  Matrix      sfuncs     = shape_->getShapeFunctions();

  // old step and current element vector state:
  // displacement

  Vector      disp0(dispCount);
  Vector      disp(dispCount);

  // old step and current deformation gradient

  Matrix      defGrad0(rank_, rank_);
  Matrix      defGrad(rank_, rank_);

  // current 2nd Piola-Kirchhoff stress, material tangent dS/dE,
  // and old step and current Green-Lagrange strain

  Matrix      stiff(strCount, strCount);
  Vector      stress(strCount);
  Vector      strain0(strCount);
  Vector      strain(strCount);

  // internal force vector

  Vector      elemForce(dispCount);

  // element stiffness matrix

  Matrix      elemMat(dispCount, dispCount);

  // nonlinear B matrix B_L(F) and its transpose

  Matrix      bd(strCount, dispCount);
  Matrix      bdt        = bd.transpose();

  IdxVector   inodes(nodeCount);
  IdxVector   dispDofs(dispCount);

  Vector      ipWeights(ipCount);
  Vector      radii(ipCount);

  MChain1     mc1;
  MChain3     mc3;

  double      wip;

  // Iterate over all elements assigned to this model.

  for (int ie = 0; ie < ielemCount; ie++)
  {
    // Get the global element index.

    int  ielem = ielems[ie];

    // Get the element coordinates and DOFs.

    elems_.getElemNodes(inodes,    ielem);
    nodes_.getSomeCoords(coords,   inodes);
    dofs_->getDofIndices(dispDofs, inodes, dofTypes_);

    // Compute the derivatives of the element shape functions with
    // respect to the reference coordinates in the integration points.

    shape_->getShapeGradients(grads, ipWeights, coords);

    // Axisymmetric: ring weights 2 pi R w (R: reference radius)

    if (axisym_)
    {
      getAxiWeights(radii, ipWeights, coords, sfuncs);
    }

    // Get old step and current nodal displacements

    disp0 = select(state0, dispDofs);
    disp  = select(state,  dispDofs);

    // Initialize the internal forces
    // and the tangent stiffness matrix

    elemForce  = 0.0;

    if (mbuilder != nullptr)
    {
      elemMat    = 0.0;
    }

    // Loop on integration points

    for (int ip = 0; ip < ipCount; ip++)
    {

      // get the corresponding material point ipoint
      // of element ielem integration point ip from the mapping

      const int    ipoint = ipMpMap_(ielem, ip);

      const Matrix grad   = grads(ALL, ALL, ip);

      // Compute the deformation gradient F = I + du/dX and the
      // Green-Lagrange strain E = 1/2 (F^T F - I), Voigt form.

      getDeformationGradient(defGrad0, disp0, grad);
      getDeformationGradient(defGrad,  disp,  grad);

      getGreenLagrangeStrain(strain0, defGrad0);
      getGreenLagrangeStrain(strain,  defGrad);

      // Axisymmetric: hoop stretch F_tt = 1 + u_r / R and hoop
      // strain E_tt = (F_tt^2 - 1) / 2 in Voigt slot 2

      double ftt = 1.0;

      if (axisym_)
      {
        const double ftt0 =
          getHoopStretch(disp0, sfuncs(ALL, ip), radii[ip]);

        ftt = getHoopStretch(disp, sfuncs(ALL, ip), radii[ip]);

        strain0[2] = 0.5 * (ftt0 * ftt0 - 1.0);
        strain [2] = 0.5 * (ftt  * ftt  - 1.0);
      }

      checkDeformationGradient(defGrad, ftt);

      // Compute the nonlinear B-matrix, dE = B_L(F) du

      getBMatrixLin_(bd, defGrad, grad);

      // Axisymmetric: dE_tt = F_tt du_r / R

      if (axisym_)
      {
        setHoopRow(bd, sfuncs(ALL, ip), ftt / radii[ip]);
      }

      // Update the material model: 2nd Piola-Kirchhoff stress
      // and tangent dS/dE

      material_->update(stress, stiff,
                        strain0, strain,
                        time0, time,
                        0.0, 0.0,
                        ipoint);

      // compute the stiffness matrix: material part
      // B_L^T D B_L and geometric (initial stress) part

      wip         = ipWeights[ip];

      if (mbuilder != nullptr)
      {
        elemMat    += wip * mc3.matmul(bdt, stiff, bd);

        addGeomNonlinElemMat(elemMat, stress, grad, wip);

        if (axisym_)
        {
          addAxiGeomNonlinElemMat(elemMat, stress[2],
                                  sfuncs(ALL, ip), radii[ip], wip);
        }
      }

      // compute internal forces B_L^T S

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
//   getMatrix2_
//-----------------------------------------------------------------------

// compute the mass matrix
// current implementation: consistent mass matrix, reference density

void TotalLagrangianContinuumModel::getMatrix2_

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

  // Mass density matrix (isotropic, reference configuration)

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

    // Compute the integration point weights.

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

    // Add the element mass matrix to the global mass matrix.

    mbuilder.addBlock(idofs, idofs, elemMat);

  }
}

//-----------------------------------------------------------------------
//   initializeIPMPMap_
//-----------------------------------------------------------------------


void  TotalLagrangianContinuumModel::initializeIPMPMap_()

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


bool TotalLagrangianContinuumModel::getTable_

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

  // Cauchy stresses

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

  // 2nd Piola-Kirchhoff stresses

  if (name == "pk2" && onNodes)
  {
    getPK2Stress_(*table, weights, globdat);
    return true;
  }

  if (name == "pk2" && onElems)
  {
    getElemPK2Stress_(*table, weights, globdat);
    return true;
  }

  // Green-Lagrange strains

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

  return false;
}


//-----------------------------------------------------------------------
//   getStress_, getElemStress_, getPK2Stress_, getElemPK2Stress_,
//   getStrain_, getElemStrain_
//-----------------------------------------------------------------------


void TotalLagrangianContinuumModel::getStress_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, CAUCHY_STRESS, true, globdat);
}


void TotalLagrangianContinuumModel::getElemStress_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, CAUCHY_STRESS, false, globdat);
}


void TotalLagrangianContinuumModel::getPK2Stress_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, PK2_STRESS, true, globdat);
}


void TotalLagrangianContinuumModel::getElemPK2Stress_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, PK2_STRESS, false, globdat);
}


void TotalLagrangianContinuumModel::getStrain_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, GL_STRAIN, true, globdat);
}


void TotalLagrangianContinuumModel::getElemStrain_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, GL_STRAIN, false, globdat);
}


//-----------------------------------------------------------------------
//   getPostData_
//-----------------------------------------------------------------------

/** Stresses/strains are evaluated in the integration points.
 *  Nodal output: every integration point value is distributed to the
 *  element nodes with the shape functions as weights (the caller
 *  divides by the accumulated weights -> smoothed nodal field).
 *  Element output: the integration point mean is added with weight 1.
 *
 *  Note: stresses are re-evaluated with material_->update() at the
 *  converged state. This is exact for hyperelastic materials; materials
 *  with history must make update() idempotent for a converged step.
 */

void TotalLagrangianContinuumModel::getPostData_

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
  Matrix      defGrad0(rank_, rank_);
  Matrix      defGrad(rank_, rank_);
  Matrix      stiff(strCount, strCount);
  Vector      stress(strCount);    // 2nd Piola-Kirchhoff
  Vector      cauchy(strCount);
  Vector      strain0(strCount);   // Green-Lagrange
  Vector      strain(strCount);

  IdxVector   inodes(nodeCount);
  IdxVector   dispDofs(dispCount);
  Vector      ipWeights(ipCount);
  Vector      radii(ipCount);

  Matrix      ndData(nodeCount, strCount);
  Vector      ndWeights(nodeCount);
  Vector      elData(strCount);

  // Add (or find) the table columns

  IdxVector   jcols(strCount);

  for (int i = 0; i < strCount; i++)
  {
    jcols[i] = table.addColumn(STRESS_NAMES[rank_][i]);
  }

  for (int ie = 0; ie < ielemCount; ie++)
  {
    const int  ielem = ielems[ie];

    elems_.getElemNodes(inodes,    ielem);
    nodes_.getSomeCoords(coords,   inodes);
    dofs_->getDofIndices(dispDofs, inodes, dofTypes_);

    shape_->getShapeGradients(grads, ipWeights, coords);

    // Axisymmetric: ring weights 2 pi R w (R: reference radius)

    if (axisym_)
    {
      getAxiWeights(radii, ipWeights, coords, sfuncs);
    }

    disp0 = select(state0, dispDofs);
    disp  = select(state,  dispDofs);

    ndData    = 0.0;
    ndWeights = 0.0;
    elData    = 0.0;

    for (int ip = 0; ip < ipCount; ip++)
    {
      const int    ipoint = ipMpMap_(ielem, ip);

      const Matrix grad   = grads(ALL, ALL, ip);

      getDeformationGradient(defGrad0, disp0, grad);
      getDeformationGradient(defGrad,  disp,  grad);

      getGreenLagrangeStrain(strain0, defGrad0);
      getGreenLagrangeStrain(strain,  defGrad);

      // Axisymmetric: hoop stretch F_tt = 1 + u_r / R and hoop
      // strain E_tt = (F_tt^2 - 1) / 2 in Voigt slot 2

      double ftt = 1.0;

      if (axisym_)
      {
        const double ftt0 =
          getHoopStretch(disp0, sfuncs(ALL, ip), radii[ip]);

        ftt = getHoopStretch(disp, sfuncs(ALL, ip), radii[ip]);

        strain0[2] = 0.5 * (ftt0 * ftt0 - 1.0);
        strain [2] = 0.5 * (ftt  * ftt  - 1.0);
      }

      if (what != GL_STRAIN)
      {
        material_->update(stress, stiff,
                          strain0, strain,
                          time0, time,
                          0.0, 0.0,
                          ipoint);
      }

      if (what == CAUCHY_STRESS)
      {
        // sigma = F S F^T / J

        getCauchyStress(cauchy, defGrad, stress, ftt);
      }

      const Vector& value = (what == CAUCHY_STRESS) ? cauchy :
                            (what == PK2_STRESS)    ? stress : strain;

      if (nodal)
      {
        ndData    += matmul(sfuncs(ALL, ip), value);
        ndWeights += sfuncs(ALL, ip);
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


void TotalLagrangianContinuumModel::getIntVars_

  (XTable&          table,
   const Vector&    weights)
{
  // No internal variables for the currently supported materials.
}

//-----------------------------------------------------------------------
//   checkCommit_
//-----------------------------------------------------------------------

void TotalLagrangianContinuumModel::checkCommit_

  (const Properties&  params)

{
  // material -> checkCommit (ipoint) only for damage or plasticity!
}

//=======================================================================
//   related functions
//=======================================================================

//-----------------------------------------------------------------------
//   newTotalLagrangianContinuumModel
//-----------------------------------------------------------------------


/// Factory function for the jive ModelFactory.
static Ref<Model>     newTotalLagrangianContinuumModel

  (const String&       name,
   const Properties&   conf,
   const Properties&   props,
   const Properties&   globdat)

{
  return newInstance<TotalLagrangianContinuumModel> (name, conf, props, globdat);
}


//-----------------------------------------------------------------------
//   declareTotalLagrangianContinuumModel
//-----------------------------------------------------------------------


void declareTotalLagrangianContinuumModel()
{
  using jive::model::ModelFactory;

  ModelFactory::declare(TotalLagrangianContinuumModel::TYPE_NAME,
                        & newTotalLagrangianContinuumModel);
}
