/*
 *  Copyright (C) 2007 TU Delft. All rights reserved.
 *
 *  This class implements the gradient enhanced damage model
 *  using finite elements. The number of elements and the
 *  integration scheme/element can be changed during the
 *  simulation.
 *
 *  Author: V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *  Date: 30 November 2007
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file GradientDamageModel.cpp
 *  @brief Gradient enhanced damage model.
 *
 *  Original Author: V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *  Date: 30 November 2007
 *
 *  Updates (when, what and who)
 *     - [21 February 2024] split original code into
 *     header and source files for readability, modified
 *     getMatrix_ to return only internal force when
 *     mbuilder = nullptr, added functions to obtain the
 *     strains, stresses, and damage. (RB)
 *     - [03 December 2026] Adapted to eagle; see
 *     GradientDamageModel.h. (RB)
 */

/* Include jem and jive headers */

#include <jem/base/Error.h>
#include <jem/base/IllegalInputException.h>
#include <jive/model/Actions.h>
#include <jive/geom/Geometries.h>

/* Include other headers */

#include "fem/research/solidmech/FalconSolidMechModels.h"
#include "fem/research/solidmech/GradientDamageModel.h"

#include "util/Constants.h"
#include "util/ParallelUtils.h"

//=======================================================================
//   class GradientDamageModel
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char*  GradientDamageModel::DOF_NAMES[3]       = { "ux", "uy", "uz" };
const char*  GradientDamageModel::EQV_NAME           = "eqv";
const char*  GradientDamageModel::SHAPE_PROP         = "shape";
const char*  GradientDamageModel::MATERIAL_PROP      = "material";

// Voigt component names, indexed by rank (strain uses engineering shear)
const char*  GradientDamageModel::STRESS_NAMES[4][6] =
{
  { "",   "",   "",   "",   "",   ""   },
  { "xx", "",   "",   "",   "",   ""   },
  { "xx", "yy", "zz", "xy", "",   ""   },
  { "xx", "yy", "zz", "xy", "yz", "zx" }
};

//-----------------------------------------------------------------------
//   constructors & destructor
//-----------------------------------------------------------------------


GradientDamageModel::GradientDamageModel

  (const String&      name,
   const Properties&  conf,
   const Properties&  props,
   const Properties&  globdat) :

    Super(name)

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
  // the nonlocal equivalent strain.

  dofs_ = XDofSpace::get(nodes_.getData(), globdat);

  dofTypes_.resize(rank_ + 1);

  dispTypes_.ref(dofTypes_[slice(BEGIN, rank_)]);
  eqvTypes_ .ref(dofTypes_[slice(rank_, END)]);

  for (int i = 0; i < rank_; i++)
  {
    dispTypes_[i] = dofs_->addType(DOF_NAMES[i]);
  }

  eqvTypes_[0] = dofs_->addType(EQV_NAME);

  dofs_->addDofs(
    elems_.getUniqueNodesOf(egroup_.getIndices()),
    dofTypes_
  );

  // Create the material; it must be a damage material.

  Ref<Material> mat = newMaterial(rank_, MATERIAL_PROP, myConf, myProps, globdat);

  material_ = dynamicCast<DamageMaterial>(mat);

  if (material_ == nullptr)
  {
    throw IllegalInputException(
      context,
      "material `" + joinNames(myName_, MATERIAL_PROP) +
      "' is not a damage material; GradientDamage needs "
      "type = \"Damage\""
    );
  }

  material_->allocPoints(shape_->ipointCount() * egroup_.size());

  initializeIPMPMap_();

  // Select the correct functions for computing the B-matrix
  // and the N-matrix.

  getShapeGrads_ = getShapeGradsFunc(rank_);
  getShapeFuncs_ = getShapeFunc(rank_);
}


GradientDamageModel::~GradientDamageModel()
{}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------


void GradientDamageModel::configure

  (const Properties&  props,
   const Properties&  globdat)

{
  Properties  myProps  = props  .findProps(myName_);
  Properties  matProps = myProps.findProps(MATERIAL_PROP);

  material_->configure(matProps, globdat);

  // This model has no hoop strain terms

  if (rank_ == 2 && material_->getState() == Material::AxiSymmetric)
  {
    throw IllegalInputException(
      getContext(),
      "GradientDamage does not support AXISYMMETRIC; use "
      "PLANE_STRAIN or PLANE_STRESS"
    );
  }
}


//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------


void GradientDamageModel::getConfig(const Properties& conf,
                                    const Properties&  globdat)  const
{
  Properties  myConf  = conf  .makeProps(myName_);
  Properties  matConf = myConf.makeProps(MATERIAL_PROP);

  material_->getConfig(matConf, globdat);
}


//-----------------------------------------------------------------------
//   takeAction
//-----------------------------------------------------------------------


bool GradientDamageModel::takeAction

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

  // initialisation: constrain the mid-side eqv DOFs of quadratic
  // elements, so that eqv is interpolated one order lower than the
  // displacements

  if (action == Actions::INIT)
  {
    Ref<Constraints>  cons = Constraints::get(dofs_, globdat);

    setConstraints_(*cons);

    return true;
  }

  // the solution converged: accept the material history

  if (action == Actions::COMMIT)
  {
    material_->commit();

    return true;
  }

  // the solution was rejected: restore the material history

  if (action == Actions::CANCEL)
  {
    material_->cancel();

    return true;
  }

  // post processing: stress, strain and damage tables

  if (action == Actions::GET_TABLE)
  {
    return getTable_(params, globdat);
  }

  return false;
}


//-----------------------------------------------------------------------
//   getMatrix_
//-----------------------------------------------------------------------

/** Internal force vectors (per element):
 *
 *    f_u   = int B^T sigma
 *    f_eqv = int (N N^T + c dN dN^T) eqv - int N eps_eq(eps)
 *
 *  Tangent blocks:
 *
 *    K_uu   = int B^T (1-omega) D B
 *    K_ueqv = - int B^T (domega/dkappa) D eps N^T      (loading only)
 *    K_eqvu = - int N (d eps_eq / d eps)^T B
 *    K_eqv  =   int (N N^T + c dN dN^T)
 */

void GradientDamageModel::getMatrix_

  (Ref<MatrixBuilder>  mbuilder,
   const Vector&       force,
   const Vector&       state)

{
  IdxVector   ielems     = egroup_.getIndices();

  const int   ielemCount = ielems.size();
  const int   nodeCount  = shape_->nodeCount();
  const int   ipCount    = shape_->ipointCount();
  const int   strCount   = STRAIN_COUNTS[rank_];

  // number of displacement and nonlocal equivalent strain dofs

  const int   dispCount  = nodeCount * rank_;
  const int   eqvCount   = nodeCount;

  Cubix       grads(rank_, nodeCount, ipCount);
  Matrix      coords(rank_, nodeCount);
  Matrix      sfuncs     = shape_->getShapeFunctions();

  // element state: nonlocal equivalent strain and displacement

  Vector      eqv(eqvCount);
  Vector      disp(dispCount);

  Matrix      stiff(strCount, strCount);
  Vector      stress(strCount);
  Vector      strain(strCount);
  Vector      effStress(strCount);

  // internal force vectors (displacement and eqv dofs)

  Vector      elemForce1(dispCount);
  Vector      elemForce2(eqvCount);

  // element matrices (four blocks)

  Matrix      elemMat1(dispCount, dispCount); // disp-disp
  Matrix      elemMat2(dispCount, eqvCount);  // disp-eqv
  Matrix      elemMat3(eqvCount,  dispCount); // eqv -disp
  Matrix      elemMat4(eqvCount,  eqvCount);  // eqv -eqv

  // B matrices of the displacement and the eqv dofs

  Matrix      bd(strCount, dispCount);
  Matrix      bdt        = bd.transpose();

  Matrix      be(rank_, eqvCount);
  Matrix      bet        = be.transpose();

  IdxVector   inodes(nodeCount);
  IdxVector   eqvDofs(eqvCount);
  IdxVector   dispDofs(dispCount);

  Vector      ipWeights(ipCount);

  MChain1     mc1;
  MChain2     mc2;
  MChain3     mc3;

  // gradient parameter and elastic stiffness

  const double c  = material_->giveLengthScale();
  const Matrix D  = material_->giveElasticMatrix();

  // Iterate over all elements assigned to this model.

  for (int ie = 0; ie < ielemCount; ie++)
  {
    // Get the global element index.

    const int  ielem = ielems[ie];

    // Get the element coordinates and DOFs.

    elems_.getElemNodes(inodes,    ielem);
    nodes_.getSomeCoords(coords,   inodes);
    dofs_->getDofIndices(eqvDofs,  inodes, eqvTypes_);
    dofs_->getDofIndices(dispDofs, inodes, dispTypes_);

    // Compute the spatial derivatives of the element shape
    // functions in the integration points.

    shape_->getShapeGradients(grads, ipWeights, coords);

    // Get the nodal values of the nonlocal equivalent strain and
    // the displacements.

    eqv  = select(state, eqvDofs);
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

      // shape functions, B-matrix of the displacements and
      // gradients of the eqv shape functions

      const Vector N = sfuncs(ALL, ip);

      getShapeGrads_(bd, grads(ALL, ALL, ip));

      be = grads(ALL, ALL, ip);

      // strain and nonlocal equivalent strain

      matmul(strain, bd, disp);

      const double eqvIp = dot(N, eqv);

      // update the material

      material_->updateNonlocal(stress, stiff, strain, eqvIp, ipoint);

      // element matrices

      if (mbuilder != nullptr)
      {
        elemMat1 += wip * mc3.matmul(bdt, stiff, bd);

        elemMat3 -= wip * matmul(N, mc1.matmul(bdt,
                                               material_->getdEpsBardEps(strain)));

        // disp-eqv block, only when the damage grows

        if (material_->isLoading(ipoint))
        {
          const double dOmega =
            material_->getdOmegadKappa(material_->giveHistory(ipoint));

          matmul(effStress, D, strain);

          elemMat2 -= (wip * dOmega) *
                      matmul(mc1.matmul(bdt, effStress), N);
        }
      }

      elemMat4   += wip * (matmul(N, N) + c * mc2.matmul(bet, be));

      // internal forces

      elemForce1 += wip * mc1.matmul(bdt, stress);
      elemForce2 -= (wip * material_->getEquiStrain(strain)) * N;

    }  // end of loop on integration points

    elemForce2 += mc1.matmul(elemMat4, eqv);

    // Assembly ...

    if (mbuilder != nullptr)
    {
      mbuilder->addBlock(dispDofs, dispDofs, elemMat1);
      mbuilder->addBlock(dispDofs, eqvDofs,  elemMat2);
      mbuilder->addBlock(eqvDofs,  dispDofs, elemMat3);
      mbuilder->addBlock(eqvDofs,  eqvDofs,  elemMat4);
    }

    select(force, dispDofs) += elemForce1;
    select(force, eqvDofs)  += elemForce2;
  }
}


//-----------------------------------------------------------------------
//   getMatrix2_
//-----------------------------------------------------------------------

// compute the mass matrix of the displacement dofs
// current implementation: consistent mass matrix

void GradientDamageModel::getMatrix2_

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
//   setConstraints_
//-----------------------------------------------------------------------


void GradientDamageModel::setConstraints_(Constraints& cons)
{
  using jive::geom::Geometries;

  IdxVector     ielems     = egroup_.getIndices();

  const int     ielemCount = ielems   .size();
  const int     nodeCount  = shape_->nodeCount();

  const String  shapeGeom  = shape_->getGeometry();

  IdxVector     inodes(nodeCount);
  IdxVector     idofs(nodeCount);
  IdxVector     jdofs(2);
  Vector        coeffs(2);

  IntMatrix     cdofs;

  // Linear elements: nothing to constrain

  if ((shapeGeom == Geometries::LINE        && nodeCount == 2) ||
      (shapeGeom == Geometries::TRIANGLE    && nodeCount == 3) ||
      (shapeGeom == Geometries::SQUARE      && nodeCount == 4) ||
      (shapeGeom == Geometries::TETRAHEDRON && nodeCount == 4) ||
      (shapeGeom == Geometries::CUBE        && nodeCount == 8))
  {
    return;
  }

  System::info() << myName_
                 << " : constraining mid-side eqv dofs ...\n";

  // Determine which equivalent strain DOFS are to be constrained. The
  // first row of the cdofs matrix contains the DOF indices to be
  // constrained, and the other two rows contain the DOF indices of
  // the two independent nodes. Note that the DOF indices are local
  // with respect to an element. They will be translated to global DOF
  // indices below.

  if      (shapeGeom == Geometries::LINE && nodeCount == 3)
  {
    cdofs.resize(3, 1);

    // Constrain the mid node.

    cdofs(0, 0) = 1;
    cdofs(1, 0) = 0;
    cdofs(2, 0) = 2;
  }
  else if (shapeGeom == Geometries::TRIANGLE && nodeCount == 6)
  {
    cdofs.resize(3, 3);

    // Constrain the mid nodes on each edge.

    cdofs(0, 0) = 1;
    cdofs(1, 0) = 0;
    cdofs(2, 0) = 2;

    cdofs(0, 1) = 3;
    cdofs(1, 1) = 2;
    cdofs(2, 1) = 4;

    cdofs(0, 2) = 5;
    cdofs(1, 2) = 4;
    cdofs(2, 2) = 0;
  }
  else if (shapeGeom == Geometries::SQUARE && nodeCount == 8)
  {
    cdofs.resize(3, 4);

    // Constrain the mid nodes on each edge.

    cdofs(0, 0) = 1;
    cdofs(1, 0) = 0;
    cdofs(2, 0) = 2;

    cdofs(0, 1) = 3;
    cdofs(1, 1) = 2;
    cdofs(2, 1) = 4;

    cdofs(0, 2) = 5;
    cdofs(1, 2) = 4;
    cdofs(2, 2) = 6;

    cdofs(0, 3) = 7;
    cdofs(1, 3) = 6;
    cdofs(2, 3) = 0;
  }
  else
  {
    throw IllegalInputException(
      getContext(),
      String::format(
        "unsupported shape geometry: %S%d",
        &shapeGeom,
        nodeCount
      )
    );
  }

  // Determine the constraint coefficients.

  coeffs = 0.5;

  // Iterate over all elements assigned to this model.

  for (int ie = 0; ie < ielemCount; ie++)
  {
    const int  ielem = ielems[ie];

    elems_.getElemNodes(inodes, ielem);
    dofs_->getDofIndices(idofs,  inodes, eqvTypes_);

    for (int j = 0; j < cdofs.size(1); j++)
    {
      // Get the global index of the DOF to be constrained.

      const int  idof = idofs[cdofs(0, j)];

      // Skip DOFs that are already constrained.

      if (cons.isSlaveDof(idof))
      {
        continue;
      }

      // Get the global indices of the two master DOFs.

      jdofs[0] = idofs[cdofs(1, j)];
      jdofs[1] = idofs[cdofs(2, j)];

      // u[idof] = 0.5 u[jdofs[0]] + 0.5 u[jdofs[1]]

      cons.addConstraint(idof, jdofs, coeffs);
    }
  }
}


//-----------------------------------------------------------------------
//   initializeIPMPMap_
//-----------------------------------------------------------------------


void  GradientDamageModel::initializeIPMPMap_()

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


bool GradientDamageModel::getTable_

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

  if (name == "damage")
  {
    onNodes ? getDamage_(*table, weights, globdat)
    : getElemDamage_(*table, weights, globdat);
    return true;
  }

  return false;
}


//-----------------------------------------------------------------------
//   getStress_, getElemStress_, getStrain_, getElemStrain_,
//   getDamage_, getElemDamage_
//-----------------------------------------------------------------------


void GradientDamageModel::getStress_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, STRESS, true, globdat);
}


void GradientDamageModel::getElemStress_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, STRESS, false, globdat);
}


void GradientDamageModel::getStrain_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, STRAIN, true, globdat);
}


void GradientDamageModel::getElemStrain_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, STRAIN, false, globdat);
}


void GradientDamageModel::getDamage_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, DAMAGE, true, globdat);
}


void GradientDamageModel::getElemDamage_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, DAMAGE, false, globdat);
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
 *  The stress is (1 - omega) D eps with the current damage of the
 *  material; the material history is not changed.
 */

void GradientDamageModel::getPostData_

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
  const int   valCount   = (what == DAMAGE) ? 1 : strCount;

  Vector      state;

  StateVector::get(state, dofs_, globdat);

  const Matrix D = material_->giveElasticMatrix();

  Cubix       grads(rank_, nodeCount, ipCount);
  Matrix      coords(rank_, nodeCount);
  Matrix      sfuncs = shape_->getShapeFunctions();

  Vector      disp(dispCount);
  Vector      strain(strCount);
  Vector      value(valCount);
  Matrix      bd(strCount, dispCount);

  IdxVector   inodes(nodeCount);
  IdxVector   dispDofs(dispCount);
  Vector      ipWeights(ipCount);

  Matrix      ndData(nodeCount, valCount);
  Vector      ndWeights(nodeCount);
  Vector      elData(valCount);

  // Add (or find) the table columns

  IdxVector   jcols(valCount);

  if (what == DAMAGE)
  {
    jcols[0] = table.addColumn("damage");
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
    dofs_->getDofIndices(dispDofs, inodes, dispTypes_);

    shape_->getShapeGradients(grads, ipWeights, coords);

    disp = select(state, dispDofs);

    ndData    = 0.0;
    ndWeights = 0.0;
    elData    = 0.0;

    for (int ip = 0; ip < ipCount; ip++)
    {
      const int    ipoint = ipMpMap_(ielem, ip);
      const double omega  = material_->giveOmega(ipoint);

      if (what == DAMAGE)
      {
        value[0] = omega;
      }
      else
      {
        getShapeGrads_(bd, grads(ALL, ALL, ip));

        matmul(strain, bd, disp);

        if (what == STRESS)
        {
          matmul(value, D, strain);

          value *= (1.0 - omega);
        }
        else
        {
          value = strain;
        }
      }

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

//=======================================================================
//   related functions
//=======================================================================

//-----------------------------------------------------------------------
//   newGradientDamageModel
//-----------------------------------------------------------------------


/// Factory function for the jive ModelFactory.
static Ref<Model>     newGradientDamageModel

  (const String&       name,
   const Properties&   conf,
   const Properties&   props,
   const Properties&   globdat)

{
  return newInstance<GradientDamageModel> (name, conf, props, globdat);
}


//-----------------------------------------------------------------------
//   declareGradientDamageModel
//-----------------------------------------------------------------------


void declareGradientDamageModel()
{
  using jive::model::ModelFactory;

  ModelFactory::declare("GradientDamage", & newGradientDamageModel);
}
