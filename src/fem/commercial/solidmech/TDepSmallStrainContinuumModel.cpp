
/** @file TDepSmallStrainContinuumModel.cpp
 *  @brief Small strain continuum finite element model (any SMALL_STRAIN
 *         material) with a nodal temperature field from NodeTables.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 02 March 2022
 *
 *  Updates (when, what and who)
 *     - [25 March 2022] added option for integration
 *       point averaged element data. getElemStress_
 *       and getElemStrain_ are the new functions.
 *       (RB)
 *     - [08 December 2026] Copied from SmallStrainContinuumModel
 *       (fem/research). Added TEMP_TABLE_TIMES and TEMP_TABLE_PROP:
 *       nodal temperatures from NodeTables, interpolated in time and
 *       to the integration points, are passed to the material. (RB)
 *
 */

/* Include jem and jive headers */

#include <jem/base/Error.h>
#include <jem/base/IllegalInputException.h>
#include <jem/base/rtti.h>
#include <jive/model/Actions.h>

/* Include other headers */

#include "fem/commercial/solidmech/CommercialSolidMechModels.h"
#include "fem/commercial/solidmech/TDepSmallStrainContinuumModel.h"

#include "util/Constants.h"
#include "util/ParallelUtils.h"

//=======================================================================
//   class TDepSmallStrainContinuumModel
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char*  TDepSmallStrainContinuumModel::DOF_NAMES[3]         = { "ux", "uy", "uz" };
const char*  TDepSmallStrainContinuumModel::SHAPE_PROP           = "shape";
const char*  TDepSmallStrainContinuumModel::MATERIAL_PROP        = "material";
const char*  TDepSmallStrainContinuumModel::TEMP_TABLE_TIMES     = "tempTableTimes";
const char*  TDepSmallStrainContinuumModel::TEMP_TABLE_PROP      = "tempTables";

// Voigt component names, indexed by rank (strain uses engineering shear)
const char*  TDepSmallStrainContinuumModel::STRESS_NAMES[4][6]   =
{
  { "",   "",   "",   "",   "",   ""   },
  { "xx", "",   "",   "",   "",   ""   },
  { "xx", "yy", "zz", "xy", "",   ""   },
  { "xx", "yy", "zz", "xy", "yz", "zx" }
};

//-----------------------------------------------------------------------
//   constructors & destructor
//-----------------------------------------------------------------------


TDepSmallStrainContinuumModel::TDepSmallStrainContinuumModel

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

  // This model computes small strains and expects Cauchy stresses,
  // so only small strain materials are allowed.

  if (material_->getKinematics() != Material::SMALL_STRAIN)
  {
    throw IllegalInputException(
      context,
      "material `" + joinNames(myName_, MATERIAL_PROP) +
      "' is a large strain material; TDepSmallStrainContinuum needs a "
      "small strain material (e.g. Hooke)"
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


TDepSmallStrainContinuumModel::~TDepSmallStrainContinuumModel()
{}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------


void TDepSmallStrainContinuumModel::configure

  (const Properties&  props,
   const Properties&  globdat)

{

  Properties  myProps  = props  .findProps(myName_);
  Properties  matProps = myProps.findProps(MATERIAL_PROP);

  material_->configure(matProps, globdat);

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


void TDepSmallStrainContinuumModel::getConfig(const Properties& conf,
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


bool TDepSmallStrainContinuumModel::takeAction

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
    double             time(0.0);

    params.get(mbuilder, ActionParams::MATRIX2);
    globdat.find(time, Globdat::TIME);

    getMatrix2_(*mbuilder, time);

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


void TDepSmallStrainContinuumModel::getMatrix_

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

  // current
  Matrix      stiff(strCount, strCount);
  Vector      stress(strCount);
  Vector      strain0(strCount);
  Vector      strain(strCount);

  // internal force vector

  Vector      elemForce(dispCount);

  // element stiffness matrix

  Matrix      elemMat(dispCount, dispCount);

  // B matrix and its transpose

  Matrix      bd(strCount, dispCount);
  Matrix      bdt        = bd.transpose();

  IdxVector   inodes(nodeCount);
  IdxVector   dispDofs(dispCount);

  Vector      ipWeights(ipCount);
  Vector      radii(ipCount);

  // nodal temperatures at the old and current time

  Vector      ndTemp0(nodeCount);
  Vector      ndTemp(nodeCount);

  MChain1     mc1;
  MChain2     mc2;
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

    // Compute the spatial derivatives of the element shape
    // functions in the integration points.

    shape_->getShapeGradients(grads, ipWeights, coords);

    // Axisymmetric: ring weights 2 pi r w

    if (axisym_)
    {
      getAxiWeights(radii, ipWeights, coords, sfuncs);
    }

    // Get old step and current nodal displacements

    disp0 = select(state0, dispDofs);
    disp  = select(state, dispDofs);

    // Get old step and current nodal temperatures

    getNodeTemps_(ndTemp0, inodes, time0);
    getNodeTemps_(ndTemp,  inodes, time);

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

      const int ipoint = ipMpMap_(ielem, ip);

      // Compute the B-matrix for this integration point.

      getShapeGrads_(bd, grads(ALL, ALL, ip));

      // Axisymmetric: hoop strain eps_tt = u_r / r

      if (axisym_)
      {
        setHoopRow(bd, sfuncs(ALL, ip), 1.0 / radii[ip]);
      }

      // Compute the total strain for this integration point.

      matmul(strain0,  bd, disp0);
      matmul(strain,   bd, disp);

      // Interpolate the temperatures to this integration point

      const double temp0 = dot(sfuncs(ALL, ip), ndTemp0);
      const double temp  = dot(sfuncs(ALL, ip), ndTemp);

      // Update the material model

      material_->update(stress, stiff,
                        strain0, strain,
                        time0, time,
                        temp0, temp,
                        ipoint);

      // compute the stiffness matrix

      wip         = ipWeights[ip];

      if (mbuilder != nullptr)
      {
        elemMat    += wip * mc3.matmul(bdt, stiff, bd);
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
//   getMatrix2_
//-----------------------------------------------------------------------

// compute the mass matrix
// current implementation: consistent mass matrix

void TDepSmallStrainContinuumModel::getMatrix2_

  (MatrixBuilder&          mbuilder,
   const double            time)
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
  Vector      ndTemp(nodeCount);

  MChain3     mc3;

  // Mass density matrix (isotropic). For a TDepMaterial the density
  // is evaluated at the integration point temperature.

  double      rho = material_->getDensity();

  R = 0.0;

  // Iterate over all elements assigned to this model.

  for (int ie = 0; ie < ielemCount; ie++)
  {
    // Get the global element index.

    int  ielem = ielems[ie];

    // Get the element coordinates and DOFs.

    elems_.getElemNodes(inodes, ielem);
    nodes_.getSomeCoords(coords, inodes);
    dofs_->getDofIndices(idofs,  inodes, dofTypes_);

    // Compute the spatial derivatives of the element shape
    // functions in the integration points.

    shape_->getShapeGradients(grads, ipWeights, coords);

    // Axisymmetric: ring weights 2 pi r w

    if (axisym_)
    {
      getAxiWeights(radii, ipWeights, coords, sfuncs);
    }

    // Nodal temperatures at the current time

    if (tdepMat_)
    {
      getNodeTemps_(ndTemp, inodes, time);
    }

    // Assemble the element matrix and the internal force vector.

    elemMat   = 0.0;

    for (int ip = 0; ip < ipCount; ip++)
    {
      // compute matrix of shpae function N

      getShapeFuncs_(N, sfuncs(ALL, ip));

      if (tdepMat_)
      {
        rho = tdepMat_->getDensity(dot(sfuncs(ALL, ip), ndTemp));
      }

      for (int i = 0; i < rank_ ; i++)
      {
        R(i, i) = rho;
      }

      // Add the contribution of this integration point.

      elemMat   += ipWeights[ip] * mc3.matmul(Nt, R, N);
    }

    // Add the element secant matrix to the global stiffness matrix.

    mbuilder.addBlock(idofs, idofs, elemMat);

  }
}

//-----------------------------------------------------------------------
//   initializeIPMPMap_
//-----------------------------------------------------------------------


void  TDepSmallStrainContinuumModel::initializeIPMPMap_()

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


bool TDepSmallStrainContinuumModel::getTable_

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

  return false;
}


//-----------------------------------------------------------------------
//   getStress_, getElemStress_, getStrain_, getElemStrain_
//-----------------------------------------------------------------------


void TDepSmallStrainContinuumModel::getStress_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, true, true, globdat);
}


void TDepSmallStrainContinuumModel::getElemStress_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, true, false, globdat);
}


void TDepSmallStrainContinuumModel::getStrain_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, false, true, globdat);
}


void TDepSmallStrainContinuumModel::getElemStrain_

  (XTable&            table,
   const Vector&      weights,
   const Properties&  globdat)

{
  getPostData_(table, weights, false, false, globdat);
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
 *  converged state. This is exact for elastic materials; materials
 *  with history must make update() idempotent for a converged step.
 */

void TDepSmallStrainContinuumModel::getPostData_

  (XTable&            table,
   const Vector&      weights,
   const bool         wantStress,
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
  Matrix      stiff(strCount, strCount);
  Vector      stress(strCount);
  Vector      strain0(strCount);
  Vector      strain(strCount);
  Matrix      bd(strCount, dispCount);

  IdxVector   inodes(nodeCount);
  IdxVector   dispDofs(dispCount);
  Vector      ipWeights(ipCount);
  Vector      radii(ipCount);

  Matrix      ndData(nodeCount, strCount);
  Vector      ndWeights(nodeCount);
  Vector      elData(strCount);

  Vector      ndTemp0(nodeCount);
  Vector      ndTemp(nodeCount);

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

    // Axisymmetric: ring weights 2 pi r w

    if (axisym_)
    {
      getAxiWeights(radii, ipWeights, coords, sfuncs);
    }

    disp0 = select(state0, dispDofs);
    disp  = select(state,  dispDofs);

    getNodeTemps_(ndTemp0, inodes, time0);
    getNodeTemps_(ndTemp,  inodes, time);

    ndData    = 0.0;
    ndWeights = 0.0;
    elData    = 0.0;

    for (int ip = 0; ip < ipCount; ip++)
    {
      const int ipoint = ipMpMap_(ielem, ip);

      getShapeGrads_(bd, grads(ALL, ALL, ip));

      // Axisymmetric: hoop strain eps_tt = u_r / r

      if (axisym_)
      {
        setHoopRow(bd, sfuncs(ALL, ip), 1.0 / radii[ip]);
      }

      matmul(strain0, bd, disp0);
      matmul(strain,  bd, disp);

      if (wantStress)
      {
        const double temp0 = dot(sfuncs(ALL, ip), ndTemp0);
        const double temp  = dot(sfuncs(ALL, ip), ndTemp);

        material_->update(stress, stiff,
                          strain0, strain,
                          time0, time,
                          temp0, temp,
                          ipoint);
      }

      const Vector& value = wantStress ? stress : strain;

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


void TDepSmallStrainContinuumModel::getIntVars_

  (XTable&          table,
   const Vector&    weights)
{
  // No internal variables for the currently supported materials.
}

//-----------------------------------------------------------------------
//   checkCommit_
//-----------------------------------------------------------------------

void TDepSmallStrainContinuumModel::checkCommit_

  (const Properties&  params)

{
  // material -> checkCommit (ipoint) only for damage or plasticity!
  //System::info() << myName_ << " : check commit ... do nothing!\n";
}

//-----------------------------------------------------------------------
//   readTempTables_
//-----------------------------------------------------------------------


void TDepSmallStrainContinuumModel::readTempTables_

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


void TDepSmallStrainContinuumModel::getNodeTemps_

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
//   newTDepSmallStrainContinuumModel
//-----------------------------------------------------------------------


/// Factory function for the jive ModelFactory.
static Ref<Model>     newTDepSmallStrainContinuumModel

  (const String&       name,
   const Properties&   conf,
   const Properties&   props,
   const Properties&   globdat)

{
  return newInstance<TDepSmallStrainContinuumModel> (name, conf, props, globdat);
}


//-----------------------------------------------------------------------
//   declareTDepSmallStrainContinuumModel
//-----------------------------------------------------------------------


void declareTDepSmallStrainContinuumModel()
{
  using jive::model::ModelFactory;

  ModelFactory::declare("TDepSmallStrainContinuum",
                        & newTDepSmallStrainContinuumModel);
}
