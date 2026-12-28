/** @file TestFixture.h
 *  @brief Mesh and model fixture of the eagle unit tests.
 *
 *  - declareAll(): registers the jive and eagle models, modules and
 *    shapes, as main() of eagle does.
 *  - Fixture: a mesh, node and element groups, and the model, built in
 *    code. Fixture::init() creates the model from the `model` block of
 *    Fixture::props with jive's fem InitModule (as eagle does), after
 *    which the model actions can be called.
 *
 *  Programs that include it must link all of src (see the makefiles).
 *  Header only.
 *
 *  Updates (when, what and who)
 *     - [17 December 2026] Created. (RB)
 */

#ifndef EAGLE_TEST_FIXTURE_H
#define EAGLE_TEST_FIXTURE_H

#include <jem/base/array/operators.h>
#include <jem/base/array/select.h>
#include <jive/algebra/FlexMatrixBuilder.h>
#include <jive/algebra/declare.h>
#include <jive/app/declare.h>
#include <jive/fem/ElementGroup.h>
#include <jive/fem/InitModule.h>
#include <jive/fem/NodeGroup.h>
#include <jive/fem/XElementSet.h>
#include <jive/fem/XNodeSet.h>
#include <jive/fem/declare.h>
#include <jive/femodel/declare.h>
#include <jive/geom/declare.h>
#include <jive/implict/declare.h>
#include <jive/model/Actions.h>
#include <jive/model/Model.h>
#include <jive/model/StateVector.h>
#include <jive/model/declare.h>
#include <jive/util/Constraints.h>
#include <jive/util/DenseTable.h>
#include <jive/util/DofSpace.h>
#include <jive/util/Globdat.h>

#include "TestUtils.h"

#include "constraints/FalconConstraintModels.h"
#include "fem/commercial/solidmech/CommercialSolidMechModels.h"
#include "fem/research/poromech/FalconPoroMechModels.h"
#include "fem/research/solidmech/FalconSolidMechModels.h"
#include "io/models/FalconIOModels.h"
#include "io/modules/FalconIOModules.h"
#include "loads/FalconLoadModels.h"
#include "solvers/implicit/BFGSModule.h"
#include "solvers/implicit/FlexArclenModule.h"
#include "solvers/implicit/HomogenizationModule.h"
#include "steppers/FalconStepperModules.h"

namespace test
{

using jive::model::Model;
using jive::util::DofSpace;

//-----------------------------------------------------------------------
//   declareAll
//-----------------------------------------------------------------------

/// Register everything that eagle's main() registers (once).

inline void declareAll ()
{
  static bool done = false;

  if (done)
  {
    return;
  }

  done = true;

  jive::geom::   declareIShapes();
  jive::geom::   declareShapes();
  jive::model::  declareModels();
  jive::fem::    declareMBuilders();
  jive::implict::declareModels();
  jive::algebra::declareMBuilders();
  jive::femodel::declareModels();

  declareFalconConstraintModels();
  declareFalconSolidMechModels();
  declareFalconPoroMechModels();
  declareCommercialSolidMechModels();
  declareFalconIOModels();
  declareFalconLoadModels();

  declareFalconIOModules();
  jive::implict::BFGSModule::declare();
  FlexArclenModule::declare();
  HomogenizationModule::declare();
  declareFalconStepperModules();

  jive::app     ::declareModules();
  jive::implict ::declareModules();
}

//-----------------------------------------------------------------------
//   class Fixture
//-----------------------------------------------------------------------

/** @brief A mesh and a model, built in code.
 *
 *  Add nodes and elements, store groups, fill `props` (the `model`
 *  block, as in a `.pro` file) and call init(). The model sees the
 *  element group "all" with every element, unless other groups are
 *  stored.
 */

class Fixture
{
 public:

  Properties                conf;     ///< Actual parameters (written by the models)
  Properties                props;    ///< Input parameters
  Properties                globdat;  ///< Global data of jive

  jive::fem::XNodeSet       nodes;    ///< Nodes of the mesh
  jive::fem::XElementSet    elems;    ///< Elements of the mesh

  Ref<Model>                model;    ///< The model made by init()
  Ref<DofSpace>             dofs;     ///< DOF space of the nodes, set by init()

  explicit Fixture () :

    conf    ((declareAll(), Properties("conf"))),
    props   ("props"),
    globdat ("globdat"),
    nodes   (jive::fem::newXNodeSet()),
    elems   (jive::fem::newXElementSet(nodes))

  {
    jive::util::Globdat::init(globdat);

    nodes.store(globdat);
    elems.store(globdat);
  }

  /// Add a node with coordinates x; returns its index.

  idx_t addNode (std::initializer_list<double> x)
  {
    return nodes.addNode(makeVector(x));
  }

  /// Add an element with the given nodes; returns its index.

  idx_t addElem (std::initializer_list<idx_t> inodes)
  {
    return elems.addElement(makeIdx(inodes));
  }

  /// Store a node group in globdat.

  void nodeGroup (const String& name, const IdxVector& inodes)
  {
    jive::fem::newNodeGroup(inodes, nodes).getData()->store(name, globdat);
  }

  /// Store a node group in globdat.

  void nodeGroup (const String& name, std::initializer_list<idx_t> inodes)
  {
    nodeGroup(name, makeIdx(inodes));
  }

  /// Store an element group in globdat.

  void elemGroup (const String& name, const IdxVector& ielems)
  {
    jive::fem::newElementGroup(ielems, elems).getData()->store(name, globdat);
  }

  /// Element group "all": every element added so far.

  void elemGroupAll (const String& name = "all")
  {
    IdxVector ielems(elems.size());

    for (idx_t i = 0; i < ielems.size(); i++)
    {
      ielems[i] = i;
    }

    elemGroup(name, ielems);
  }

  /// Create the model from props.model, the constraints and the state
  /// vectors (jive's fem InitModule).

  Ref<Model> init ()
  {
    Ref<jive::fem::InitModule> mod =
      jem::newInstance<jive::fem::InitModule>("init");

    mod->init(conf, props, globdat);

    model = Model::get(globdat, "test");
    dofs  = DofSpace::get(globdat, "test");

    return model;
  }

  /// Number of DOFs.

  idx_t dofCount () const
  {
    return dofs->dofCount();
  }

  /// Index of the DOF of a type (e.g. "ux") in a node.

  idx_t dof (idx_t inode, const char* type) const
  {
    return dofs->getDofIndex(inode, dofs->getTypeIndex(type));
  }

  /// The current state vector (a reference: changes are seen by the
  /// model).

  Vector state () const
  {
    Vector s;

    jive::model::StateVector::get(s, dofs, globdat);

    return s;
  }

  /// The state vector of the last committed step.

  Vector oldState () const
  {
    Vector s;

    jive::model::StateVector::getOld(s, dofs, globdat);

    return s;
  }

  /// Send an action to the model, without parameters; returns true if it
  /// was handled.

  bool action (const String& name)
  {
    Properties params("params");

    return model->takeAction(name, params, globdat);
  }

  /// Send an action with parameters to the model; returns true if it was
  /// handled.

  bool action (const String& name, const Properties& params)
  {
    return model->takeAction(name, params, globdat);
  }

  /// Dense tangent matrix and internal force (GET_MATRIX0).

  void getMatrix (Matrix& K, Vector& fint)
  {
    using jive::model::Actions;
    using jive::model::ActionParams;

    const idx_t n = dofCount();

    Ref<jive::algebra::FlexMatrixBuilder> mb =
      jem::newInstance<jive::algebra::FlexMatrixBuilder>("mb");

    Properties params("params");

    fint.resize(n);
    fint = 0.0;

    mb->setToZero();

    params.set(ActionParams::MATRIX0,    mb);
    params.set(ActionParams::INT_VECTOR, fint);

    model->takeAction(Actions::GET_MATRIX0, params, globdat);

    IdxVector all(n);

    for (idx_t i = 0; i < n; i++)
    {
      all[i] = i;
    }

    K.resize(n, n);
    K = 0.0;

    mb->getBlock(K, all, all);
  }

  /// Internal force only (GET_INT_VECTOR).

  Vector getIntVector ()
  {
    using jive::model::Actions;
    using jive::model::ActionParams;

    Vector     fint(dofCount());
    Properties params("params");

    fint = 0.0;

    params.set(ActionParams::INT_VECTOR, fint);

    model->takeAction(Actions::GET_INT_VECTOR, params, globdat);

    return fint;
  }

  /// External force (GET_EXT_VECTOR, with the load scale 1).

  Vector getExtVector ()
  {
    using jive::model::Actions;
    using jive::model::ActionParams;

    Vector     fext(dofCount());
    Properties params("params");

    fext = 0.0;

    params.set(ActionParams::EXT_VECTOR, fext);
    params.set(ActionParams::SCALE_FACTOR, 1.0);

    model->takeAction(Actions::GET_EXT_VECTOR, params, globdat);

    return fext;
  }

  /// Table `name` on the nodes (or the elements), as the output modules
  /// request it; values are divided by the row weights.

  Matrix getTable (const String& name, const StringVector& cols,
                   bool onNodes = true)
  {
    using jive::model::Actions;
    using jive::model::ActionParams;

    Ref<jive::util::ItemSet> items =
      onNodes ? (jive::util::ItemSet*) nodes.getData()
              : (jive::util::ItemSet*) elems.getData();

    Ref<jive::util::DenseTable> table =
      jem::newInstance<jive::util::DenseTable>(name, items);

    const idx_t rows = items->size();

    Vector     weights(rows);
    Properties params("params");

    weights = 0.0;

    params.set(ActionParams::TABLE,         table);
    params.set(ActionParams::TABLE_NAME,    name);
    params.set(ActionParams::TABLE_WEIGHTS, weights);

    model->takeAction(Actions::GET_TABLE, params, globdat);

    Matrix out(rows, cols.size());

    out = 0.0;

    for (idx_t j = 0; j < cols.size(); j++)
    {
      const idx_t jc = table->findColumn(cols[j]);

      if (jc < 0)
      {
        continue;
      }

      for (idx_t i = 0; i < rows; i++)
      {
        double v = 0.0;

        table->findValue(v, i, jc);

        out(i, j) = (weights[i] != 0.0) ? v / weights[i] : v;
      }
    }

    return out;
  }

  /// Relative error between the tangent and central differences of
  /// the internal force, at the current state.

  double tangentError (double h = 1.0e-7)
  {
    Vector s = state();
    Vector s0(s.size());
    Matrix K;
    Vector f;

    s0 = s;

    getMatrix(K, f);

    const idx_t n = s.size();

    double err = 0.0;

    for (idx_t j = 0; j < n; j++)
    {
      s    = s0;
      s[j] = s0[j] + h;
      Vector fp = getIntVector();

      s    = s0;
      s[j] = s0[j] - h;
      Vector fm = getIntVector();

      for (idx_t i = 0; i < n; i++)
      {
        err = std::max(err, std::abs((fp[i] - fm[i]) / (2.0 * h) - K(i, j)));
      }
    }

    s = s0;

    return err / std::max(maxAbs(K), 1.0e-300);
  }
};

} // namespace test

#endif
