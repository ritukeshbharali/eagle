/** @file PeriodicityConstraintsModel.cpp
 *  @brief Implementation of PeriodicityConstraintsModel (periodic, cyclic and
 *         general linear ties). See PeriodicityConstraintsModel.h.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [29 December 2026] Created. (RB)
 */

#include <array>
#include <cmath>
#include <set>

#include <jem/base/IllegalInputException.h>
#include <jem/base/array/operators.h>
#include <jem/base/array/utilities.h>
#include <jem/base/limits.h>
#include <jem/mp/Context.h>
#include <jem/mp/utilities.h>
#include <jive/fem/NodeGroup.h>
#include <jive/model/Actions.h>
#include <jive/model/ModelFactory.h>
#include <jive/mp/Globdat.h>
#include <jive/mp/ItemMask.h>
#include <jive/util/FuncUtils.h>
#include <jive/util/Globdat.h>

#include "constraints/FalconConstraintModels.h"
#include "constraints/PeriodicityConstraintsModel.h"

using jem::idx_t;
using jem::IllegalInputException;
using jem::newInstance;
using jem::Ref;
using jem::String;
using jem::util::Properties;
using jive::IdxVector;
using jive::Matrix;
using jive::StringVector;
using jive::Vector;
using jive::fem::NodeGroup;
using jive::fem::NodeSet;
using jive::model::Actions;
using jive::model::Model;
using jive::util::Constraints;
using jive::util::FuncUtils;
using jive::util::Globdat;
using jive::util::XDofSpace;


//=======================================================================
//   local functions
//=======================================================================

namespace
{

/// Coefficients below this are round-off (the coefficients are O(1)).

const double  TINY_COEFF = 1.0e-12;

/// Contradiction between equations, relative to the largest given value.

const double  CONFLICT_TOL = 1.0e-8;


Matrix identity (idx_t n)
{
  Matrix  m(n, n);

  m = 0.0;

  for (idx_t i = 0; i < n; i++)
  {
    m(i, i) = 1.0;
  }

  return m;
}


/// Rotation about a unit axis (Rodrigues); in 2D the axis is z.

Matrix rotation (idx_t rank, const Vector& axis, double degrees)
{
  const double  phi = degrees * std::acos(-1.0) / 180.0;
  const double  c   = std::cos(phi);
  const double  s   = std::sin(phi);

  Matrix  m(rank, rank);

  if (rank == 2)
  {
    m(0, 0) = c;
    m(0, 1) = -s;
    m(1, 0) = s;
    m(1, 1) = c;

    return m;
  }

  const double  w[3][3] = { {      0.0, -axis[2],  axis[1] },
                            {  axis[2],      0.0, -axis[0] },
                            { -axis[1],  axis[0],      0.0 } };

  for (idx_t i = 0; i < 3; i++)
  {
    for (idx_t j = 0; j < 3; j++)
    {
      m(i, j) = (i == j ? c : 0.0) + s * w[i][j] +
                (1.0 - c) * axis[i] * axis[j];
    }
  }

  return m;
}


/// Find a vector with n entries; a wrong size is an error.

bool findVector

  (Vector&            vec,
   const Properties&  props,
   const char*        name,
   idx_t              n)

{
  Vector  v;

  if (! props.find(v, name))
  {
    return false;
  }

  if (v.size() != n)
  {
    props.propertyError(
      name, String::format("has %d entries; should have %d", v.size(), n)
    );
  }

  vec.ref(v);

  return true;
}


/// Find an n x n matrix, given row by row.

bool findMatrix

  (Matrix&            mat,
   const Properties&  props,
   const char*        name,
   idx_t              n)

{
  Vector  v;

  if (! findVector(v, props, name, n * n))
  {
    return false;
  }

  mat.resize(n, n);

  for (idx_t i = 0; i < n; i++)
  {
    for (idx_t j = 0; j < n; j++)
    {
      mat(i, j) = v[i * n + j];
    }
  }

  return true;
}


/// The rows of a matrix in one vector.

Vector toVector (const Matrix& mat)
{
  const idx_t  n = mat.size(0);

  Vector  v(n * n);

  for (idx_t i = 0; i < n; i++)
  {
    for (idx_t j = 0; j < n; j++)
    {
      v[i * n + j] = mat(i, j);
    }
  }

  return v;
}


//-----------------------------------------------------------------------
//   class NodeGrid
//-----------------------------------------------------------------------

/// Finds points by their coordinates (the columns of a matrix). The points
/// are stored in small cells: a point within the tolerance is in the same
/// cell or in one of the neighbours.

class NodeGrid
{
 public:

  NodeGrid (const Matrix& coords, double tol, double size) :

    coords_ (coords),
    tol_    (tol),
    cell_   (4.0 * jem::max(tol, 1.0e-12 * size))

  {}

  void insert (idx_t i)
  {
    grid_.insert({cellOf_(coords_[i]), i});
  }

  /// The nearest point within the tolerance for which accept(i) is true;
  /// -1 if there is none.

  template <class Accept>
  idx_t find (const Vector& x, const Accept& accept) const
  {
    const Cell_  c = cellOf_(x);

    idx_t   found = -1;
    double  best  = tol_;

    for (int k = 0; k < 27; k++)
    {
      const Cell_  d = {{ c[0] + k % 3 - 1,
                          c[1] + (k / 3) % 3 - 1,
                          c[2] + k / 9 - 1 }};

      const auto  range = grid_.equal_range(d);

      for (auto it = range.first; it != range.second; ++it)
      {
        double  dist = 0.0;

        for (idx_t l = 0; l < x.size(); l++)
        {
          dist = jem::max(dist, std::fabs(coords_(l, it->second) - x[l]));
        }

        if (dist <= best && accept(it->second))
        {
          best  = dist;
          found = it->second;
        }
      }
    }

    return found;
  }

 private:

  typedef std::array<long long, 3>  Cell_;

  Cell_ cellOf_ (const Vector& x) const
  {
    Cell_  c = {{0, 0, 0}};

    for (idx_t k = 0; k < x.size(); k++)
    {
      c[k] = std::llround(x[k] / cell_);
    }

    return c;
  }

 private:

  const Matrix                 coords_;
  const double                 tol_;
  const double                 cell_;
  std::multimap<Cell_, idx_t>  grid_;
};

}


//=======================================================================
//   class PeriodicityConstraintsModel::System_
//=======================================================================

/// Linear equations, reduced to slaves in terms of free masters.

class PeriodicityConstraintsModel::System_
{
 public:

  /** Adds the equation sum (coefficient * dof) = rhs. The pivot is the
   *  DOF that becomes a slave, if possible (always if `force` is true).
   *  Returns the remainder of a redundant equation, otherwise zero. */

  double add

    (const std::map<idx_t, double>&  eq,
     double                          rhs,
     idx_t                           pivot,
     bool                            force)

  {
    std::map<idx_t, double>  lhs;

    // The masters in rows are free, so one pass is enough

    for (const auto& term : eq)
    {
      auto  it = rows.find(term.first);

      if (it == rows.end())
      {
        lhs[term.first] += term.second;
        continue;
      }

      rhs -= term.second * it->second.rval;

      for (const auto& m : it->second.masters)
      {
        lhs[m.first] += term.second * m.second;
      }
    }

    clean_(lhs);

    if (lhs.empty())
    {
      return rhs;
    }

    auto  best = lhs.begin();

    for (auto it = lhs.begin(); it != lhs.end(); ++it)
    {
      if (std::fabs(it->second) > std::fabs(best->second))
      {
        best = it;
      }
    }

    auto  wanted = lhs.find(pivot);

    if (wanted != lhs.end() &&
        (force || std::fabs(wanted->second) >= 0.1 * std::fabs(best->second)))
    {
      best = wanted;
    }

    const idx_t   slave = best->first;
    const double  scale = best->second;

    Row_  row;

    row.rval = rhs / scale;

    for (const auto& term : lhs)
    {
      if (term.first != slave)
      {
        row.masters[term.first] = -term.second / scale;
      }
    }

    // Eliminate the new slave from the other rows

    const std::set<idx_t>  users = users_[slave];

    for (idx_t user : users)
    {
      Row_&         other = rows[user];
      const double  c     = other.masters[slave];

      for (const auto& m : other.masters)
      {
        users_[m.first].erase(user);
      }

      other.masters.erase(slave);
      other.rval += c * row.rval;

      for (const auto& m : row.masters)
      {
        other.masters[m.first] += c * m.second;
      }

      clean_(other.masters);
      connect_(user, other);
    }

    connect_(slave, row);

    rows[slave] = row;

    return 0.0;
  }

 public:

  RowMap_                   rows;     // the slaves

 private:

  static void clean_ (std::map<idx_t, double>& terms)
  {
    for (auto it = terms.begin(); it != terms.end(); )
    {
      it = (std::fabs(it->second) < TINY_COEFF) ? terms.erase(it) : ++it;
    }
  }

  void connect_ (idx_t slave, const Row_& row)
  {
    for (const auto& m : row.masters)
    {
      users_[m.first].insert(slave);
    }
  }

 private:

  std::map<idx_t, std::set<idx_t> >
                            users_;   // the slaves of each master
};


//=======================================================================
//   class PeriodicityConstraintsModel
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------


const char*  PeriodicityConstraintsModel::TYPE_NAME         = "PeriodicityConstraints";
const char*  PeriodicityConstraintsModel::DOFS_PROP         = "dofs";
const char*  PeriodicityConstraintsModel::SCALAR_DOFS_PROP  = "scalarDofs";
const char*  PeriodicityConstraintsModel::TOLERANCE_PROP    = "tolerance";
const char*  PeriodicityConstraintsModel::CONSTRAINTS_PROP  = "constraints";
const char*  PeriodicityConstraintsModel::TYPE_PROP         = "type";
const char*  PeriodicityConstraintsModel::SLAVE_NODES_PROP  = "slaveNodes";
const char*  PeriodicityConstraintsModel::MASTER_NODES_PROP = "masterNodes";
const char*  PeriodicityConstraintsModel::JUMP_PROP         = "L";
const char*  PeriodicityConstraintsModel::TRANSLATION_PROP  = "translation";
const char*  PeriodicityConstraintsModel::ANGLE_PROP        = "angle";
const char*  PeriodicityConstraintsModel::SECTORS_PROP      = "sectors";
const char*  PeriodicityConstraintsModel::CENTER_PROP       = "center";
const char*  PeriodicityConstraintsModel::AXIS_PROP         = "axis";
const char*  PeriodicityConstraintsModel::MATRIX_PROP       = "H";
const char*  PeriodicityConstraintsModel::POSITION_MAP_PROP = "positionMap";


//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------


PeriodicityConstraintsModel::PeriodicityConstraintsModel (const String& name) :

  Super      (name),
  tolerance_ (1.0e-6)

{}


PeriodicityConstraintsModel::~PeriodicityConstraintsModel ()
{}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------


void PeriodicityConstraintsModel::configure

  (const Properties&  props,
   const Properties&  globdat)

{
  static const char*  NAMES[3] = { "ux", "uy", "uz" };

  Properties    myProps = props.getProps(myName_);
  StringVector  names;

  nodes_ = NodeSet::get(globdat, getContext());

  if (! myProps.find(dofNames_, DOFS_PROP))
  {
    dofNames_.resize(nodes_.rank());

    for (idx_t i = 0; i < dofNames_.size(); i++)
    {
      dofNames_[i] = NAMES[i];
    }
  }

  myProps.find(scalarNames_, SCALAR_DOFS_PROP);
  myProps.find(tolerance_,   TOLERANCE_PROP, 0.0, 1.0e-2);

  ties_.clear();

  myProps.get(names, CONSTRAINTS_PROP);

  for (idx_t i = 0; i < names.size(); i++)
  {
    Tie_  tie;

    tie.name = names[i];

    readTie_(tie, myProps.getProps(names[i]), globdat);
    ties_.push_back(tie);
  }
}


//-----------------------------------------------------------------------
//   readTie_
//-----------------------------------------------------------------------


void PeriodicityConstraintsModel::readTie_

  (Tie_&              tie,
   const Properties&  props,
   const Properties&  globdat) const

{
  const idx_t  rank  = nodes_.rank();
  const idx_t  ndof  = dofNames_.size();

  props.get(tie.type,    TYPE_PROP);
  props.get(tie.slaves,  SLAVE_NODES_PROP);
  props.get(tie.masters, MASTER_NODES_PROP);

  tie.angle = 0.0;
  tie.H.ref(identity(ndof));
  tie.Q.ref(identity(rank));
  tie.center.resize(rank);
  tie.center = 0.0;

  if (tie.type == "Cyclic")
  {
    if (rank < 2 || (ndof != rank && ndof != 0))
    {
      props.propertyError(
        TYPE_PROP,
        "cyclic symmetry needs a 2D or 3D mesh, and one vector dof per "
        "direction"
      );
    }

    idx_t  sectors = 0;

    const bool  hasAngle   = props.find(tie.angle, ANGLE_PROP);
    const bool  hasSectors = props.find(sectors, SECTORS_PROP);

    if (hasAngle == hasSectors)
    {
      props.propertyError(ANGLE_PROP, "give either `angle' or `sectors'");
    }

    if (hasSectors)
    {
      if (sectors < 2)
      {
        props.propertyError(SECTORS_PROP, "must be at least 2");
      }

      tie.angle = 360.0 / (double) sectors;
    }

    if (rank == 3)
    {
      tie.axis.resize(3);
      tie.axis    = 0.0;
      tie.axis[2] = 1.0;

      if (findVector(tie.axis, props, AXIS_PROP, 3))
      {
        const double  len = std::sqrt(jem::dot(tie.axis, tie.axis));

        if (! (len > 0.0))
        {
          props.propertyError(AXIS_PROP, "must not be zero");
        }

        tie.axis.ref(Vector(tie.axis / len));
      }
    }

    findVector(tie.center, props, CENTER_PROP, rank);

    tie.Q.ref(rotation(rank, tie.axis, tie.angle));

    if (ndof > 0)
    {
      tie.H.ref(tie.Q);
    }

    tie.shift.resize(rank);
    tie.shift = 0.0;
  }
  else if (tie.type == "Linear")
  {
    if (! findMatrix(tie.H, props, MATRIX_PROP, ndof))
    {
      props.propertyError(MATRIX_PROP, "is needed for the type `Linear'");
    }

    findMatrix(tie.Q, props, POSITION_MAP_PROP, rank);
  }
  else if (tie.type != "Periodic")
  {
    props.propertyError(
      TYPE_PROP,
      "unknown type `" + tie.type + "'; should be Periodic, Cyclic or Linear"
    );
  }

  findVector(tie.shift, props, TRANSLATION_PROP, rank);

  if (FuncUtils::configFuncs(tie.jump, "i, t", JUMP_PROP, props, globdat) &&
      tie.jump.size() != ndof)
  {
    props.propertyError(
      JUMP_PROP,
      String::format("has %d entries; should have %d (one per vector dof)",
                     tie.jump.size(), ndof)
    );
  }
}


//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------


void PeriodicityConstraintsModel::getConfig

  (const Properties&  conf,
   const Properties&  globdat) const

{
  Properties    myConf = conf.makeProps(myName_);
  StringVector  names((idx_t) ties_.size());

  for (idx_t i = 0; i < names.size(); i++)
  {
    names[i] = ties_[i].name;
  }

  myConf.set(DOFS_PROP,        dofNames_);
  myConf.set(SCALAR_DOFS_PROP, scalarNames_);
  myConf.set(TOLERANCE_PROP,   tolerance_);
  myConf.set(CONSTRAINTS_PROP, names);

  for (const Tie_& tie : ties_)
  {
    Properties  tieConf = myConf.makeProps(tie.name);

    tieConf.set(TYPE_PROP,         tie.type);
    tieConf.set(SLAVE_NODES_PROP,  tie.slaves);
    tieConf.set(MASTER_NODES_PROP, tie.masters);

    if (tie.type == "Cyclic")
    {
      tieConf.set(ANGLE_PROP,  tie.angle);
      tieConf.set(CENTER_PROP, tie.center);

      if (tie.axis.size() > 0)
      {
        tieConf.set(AXIS_PROP, tie.axis);
      }
    }

    if (tie.type == "Linear")
    {
      tieConf.set(MATRIX_PROP,       toVector(tie.H));
      tieConf.set(POSITION_MAP_PROP, toVector(tie.Q));
    }

    if (tie.shift.size() > 0)
    {
      tieConf.set(TRANSLATION_PROP, tie.shift);
    }

    if (tie.jump.size() > 0)
    {
      FuncUtils::getConfig(tieConf, tie.jump, JUMP_PROP);
    }
  }
}


//-----------------------------------------------------------------------
//   takeAction
//-----------------------------------------------------------------------


bool PeriodicityConstraintsModel::takeAction

  (const String&      action,
   const Properties&  params,
   const Properties&  globdat)

{
  if (action == Actions::INIT)
  {
    init_(globdat);

    return true;
  }

  if (action == Actions::GET_CONSTRAINTS)
  {
    applyConstraints_(globdat);

    return true;
  }

  return false;
}


//-----------------------------------------------------------------------
//   init_
//-----------------------------------------------------------------------


void PeriodicityConstraintsModel::init_ (const Properties& globdat)
{
  dofs_ = XDofSpace::get(nodes_.getData(), globdat);
  cons_ = Constraints::get(dofs_, globdat);

  pairs_.clear();
  own_.clear();
  external_.clear();

  for (idx_t i = 0; i < (idx_t) ties_.size(); i++)
  {
    matchNodes_(i, globdat);
  }

  initDofs_();
}


//-----------------------------------------------------------------------
//   matchNodes_
//-----------------------------------------------------------------------

/** Finds the master of each slave node by the coordinates. In a parallel
 *  run, both nodes of a pair must be on the same process. The errors
 *  are raised on all processes.
 */

void PeriodicityConstraintsModel::matchNodes_

  (idx_t              itie,
   const Properties&  globdat)

{
  const Tie_&   tie     = ties_[itie];
  const String  context = getContext() + ", constraint `" + tie.name + "'";
  const idx_t   rank    = nodes_.rank();

  Ref<jem::mp::Context>    mpx  = jive::mp::Globdat::getMPContext(globdat);
  Ref<jive::mp::ItemMask>  mask =
    jive::mp::ItemMask::get(nodes_.getData(), globdat);

  const NodeGroup  groupA =
    NodeGroup::get(tie.slaves,  nodes_, globdat, context);
  const NodeGroup  groupB =
    NodeGroup::get(tie.masters, nodes_, globdat, context);

  const IdxVector  inodesA(groupA.getIndices());
  const IdxVector  inodesB(groupB.getIndices());

  const idx_t  na = inodesA.size();
  const idx_t  nb = inodesB.size();

  Matrix  xa(rank, na);
  Matrix  xb(rank, nb);    // mapped to the slaves

  Vector  x(rank);

  for (idx_t i = 0; i < na; i++)
  {
    nodes_.getNodeCoords(x, inodesA[i]);

    xa[i] = x;
  }

  for (idx_t i = 0; i < nb; i++)
  {
    nodes_.getNodeCoords(x, inodesB[i]);

    for (idx_t k = 0; k < rank; k++)
    {
      xb(k, i) = tie.center[k];

      for (idx_t l = 0; l < rank; l++)
      {
        xb(k, i) += tie.Q(k, l) * (x[l] - tie.center[l]);
      }
    }
  }

  // Count each node once, on the process that owns it

  idx_t  countA = 0;
  idx_t  countB = 0;

  for (idx_t i = 0; i < na; i++)
  {
    countA += mask->getValue(inodesA[i]) ? 1 : 0;
  }

  for (idx_t i = 0; i < nb; i++)
  {
    countB += mask->getValue(inodesB[i]) ? 1 : 0;
  }

  countA = jem::mp::allsum(*mpx, countA);
  countB = jem::mp::allsum(*mpx, countB);

  if (countA != countB || countA == 0)
  {
    throw IllegalInputException(
      context,
      String::format(
        "the groups `%s' and `%s' have %d and %d nodes; the meshes must "
        "match", tie.slaves, tie.masters, countA, countB
      )
    );
  }

  // The translation, and the size of the groups

  double  size = 0.0;

  for (idx_t k = 0; k < rank; k++)
  {
    double  sum = 0.0;
    double  lo  =  jem::maxOf<double>();
    double  hi  = -jem::maxOf<double>();

    for (idx_t i = 0; i < na; i++)
    {
      sum += mask->getValue(inodesA[i]) ? xa(k, i) : 0.0;
      lo   = jem::min(lo, xa(k, i));
      hi   = jem::max(hi, xa(k, i));
    }

    for (idx_t i = 0; i < nb; i++)
    {
      sum -= mask->getValue(inodesB[i]) ? xb(k, i) : 0.0;
    }

    sum = jem::mp::allsum(*mpx, sum) / (double) countA;

    for (idx_t i = 0; i < nb; i++)
    {
      xb(k, i) += (tie.shift.size() > 0) ? tie.shift[k] : sum;
      lo        = jem::min(lo, xb(k, i));
      hi        = jem::max(hi, xb(k, i));
    }

    hi   =  jem::mp::allmax(*mpx, hi);
    lo   = -jem::mp::allmax(*mpx, -lo);
    size =  jem::max(size, hi - lo);
  }

  // A group of one node has no size; any tolerance will do

  const double  tol = tolerance_ * (size > 0.0 ? size : 1.0);

  NodeGrid  grid(xb, tol, size);

  for (idx_t i = 0; i < nb; i++)
  {
    grid.insert(i);
  }

  std::vector<bool>  used(nb, false);

  idx_t  badNode = -1;
  idx_t  matched = 0;

  for (idx_t i = 0; i < na; i++)
  {
    const idx_t  found = grid.find(xa[i], [&](idx_t j) { return ! used[j]; });

    if (found < 0)
    {
      badNode = inodesA[i];
      continue;
    }

    used[found] = true;
    matched++;

    pairs_.push_back({itie, inodesA[i], inodesB[found]});
  }

  if (matched < nb && badNode < 0)
  {
    for (idx_t i = 0; i < nb; i++)
    {
      badNode = used[i] ? badNode : inodesB[i];
    }
  }

  // Raise the error on all processes. Each one names its own node, if any.

  if (jem::mp::allmax(*mpx, (int) (badNode >= 0)))
  {
    String  text = "a node on another process has no match";

    if (badNode >= 0)
    {
      text = String::format(
        "node %d has no match in the other node group (tolerance %g)",
        nodes_.getNodeID(badNode), tol
      );
    }

    if (tie.type == "Cyclic")
    {
      text = text + "; check the center and the angle: the rotation is from "
             "the master to the slave nodes, positive if counterclockwise";
    }

    if (mpx->size() > 1)
    {
      text = text + "; in a parallel run both nodes of a pair must be on the "
             "same process: tie them in the input file";
    }

    throw IllegalInputException(context, text);
  }

  // Two nodes at the same position could be paired in two ways

  for (idx_t i = 0; i < nb; i++)
  {
    const idx_t  j = grid.find(xb[i], [&](idx_t k) { return k != i; });

    if (j >= 0)
    {
      throw IllegalInputException(
        context,
        String::format(
          "the nodes %d and %d are at the same position; the pairs are "
          "not unique",
          nodes_.getNodeID(inodesB[i]), nodes_.getNodeID(inodesB[j])
        )
      );
    }
  }
}


//-----------------------------------------------------------------------
//   initDofs_
//-----------------------------------------------------------------------


void PeriodicityConstraintsModel::initDofs_ ()
{
  const idx_t  nvec  = dofNames_.size();
  const idx_t  ndof  = nvec + scalarNames_.size();
  const idx_t  npair = (idx_t) pairs_.size();

  IdxVector  itypes(ndof);

  for (idx_t j = 0; j < ndof; j++)
  {
    const String  name = (j < nvec) ? dofNames_[j] : scalarNames_[j - nvec];

    itypes[j] = dofs_->findType(name);

    if (itypes[j] < 0)
    {
      throw IllegalInputException(getContext(), "unknown dof type: " + name);
    }
  }

  // Clusters of nodes that are tied to each other (union-find)

  std::map<idx_t, idx_t>  parent;

  auto  root = [&](idx_t i)
  {
    parent.insert({i, i});

    while (parent[i] != i)
    {
      parent[i] = parent[parent[i]];
      i         = parent[i];
    }

    return i;
  };

  for (const Pair_& p : pairs_)
  {
    const idx_t  ra = root(p.a);
    const idx_t  rb = root(p.b);

    parent[ra] = rb;
  }

  pairDofsA_.resize(ndof, npair);
  pairDofsB_.resize(ndof, npair);
  tiedDofs_.clear();

  for (idx_t i = 0; i < npair; i++)
  {
    const Pair_&  p = pairs_[i];

    idx_t  count = 0;

    for (idx_t j = 0; j < ndof; j++)
    {
      const idx_t  ia = dofs_->findDofIndex(p.a, itypes[j]);
      const idx_t  ib = dofs_->findDofIndex(p.b, itypes[j]);

      pairDofsA_(j, i) = ia;
      pairDofsB_(j, i) = ib;

      count += (j < nvec && ia >= 0) ? 1 : 0;

      // A scalar DOF may be absent, e.g. on the mid-side nodes of
      // Taylor-Hood elements, but then in both nodes

      if ((ia < 0) != (ib < 0))
      {
        throw IllegalInputException(
          getContext(),
          String::format("only one of the nodes %d and %d has the dof `%s'",
                         nodes_.getNodeID(p.a), nodes_.getNodeID(p.b),
                         dofs_->getTypeName(itypes[j]))
        );
      }

      if (ia >= 0)
      {
        tiedDofs_[ia] = {p.a, itypes[j], root(p.a)};
        tiedDofs_[ib] = {p.b, itypes[j], root(p.b)};
      }
    }

    if (count != 0 && count != nvec)
    {
      throw IllegalInputException(
        getContext(),
        String::format("node %d has only some of the vector dofs",
                       nodes_.getNodeID(p.a))
      );
    }
  }
}


//-----------------------------------------------------------------------
//   applyConstraints_
//-----------------------------------------------------------------------

/** The constraints of others are read again each time, because their values
 *  (and which DOFs they constrain) can change. A constraint that is still
 *  as this model has left it is not one of them.
 */

void PeriodicityConstraintsModel::applyConstraints_ (const Properties& globdat)
{
  const IdxVector  oldSlaves = cons_->getSlaveDofs();

  RowMap_  external;
  RowMap_  current;
  System_  system;

  auto  same = [](const Row_& r, const Row_& s)
  {
    return r.rval == s.rval && r.masters == s.masters;
  };

  for (idx_t k = 0; k < oldSlaves.size(); k++)
  {
    const idx_t  idof = oldSlaves[k];
    const Row_   row  = getRow_(idof);
    const auto   mine = own_.find(idof);

    current[idof] = row;

    if (mine != own_.end() && same(mine->second, row))
    {
      const auto  old = external_.find(idof);

      if (old != external_.end())
      {
        external[idof] = old->second;
      }
    }
    else if (! isReplaced_(idof, row))
    {
      external[idof] = row;
    }
  }

  // First the constraints of others, so that their slaves stay slaves

  for (const auto& e : external)
  {
    std::map<idx_t, double>  eq;

    eq[e.first] = 1.0;

    for (const auto& m : e.second.masters)
    {
      eq[m.first] -= m.second;
    }

    system.add(eq, e.second.rval, e.first, true);
  }

  addTies_(system, globdat);

  // Store the result. Constraints that do not change are not touched, and
  // if only the value changes, the structure of the matrix is kept.

  own_.clear();

  for (const auto& r : system.rows)
  {
    const auto  ext = external.find(r.first);
    const auto  cur = current .find(r.first);

    if (ext == external.end() || ! same(ext->second, r.second))
    {
      own_[r.first] = r.second;
    }

    if (cur == current.end() || cur->second.masters != r.second.masters)
    {
      setRow_(r.first, r.second);
    }
    else if (cur->second.rval != r.second.rval)
    {
      cons_->setRvalue(r.first, r.second.rval);
    }
  }

  for (const auto& c : current)
  {
    if (system.rows.find(c.first) == system.rows.end())
    {
      cons_->eraseConstraint(c.first);
    }
  }

  external_ = external;

  cons_->compress();
}


//-----------------------------------------------------------------------
//   addTies_
//-----------------------------------------------------------------------


void PeriodicityConstraintsModel::addTies_

  (System_&           system,
   const Properties&  globdat) const

{
  const idx_t  nvec = dofNames_.size();
  const idx_t  ndof = nvec + scalarNames_.size();

  // L of each tie

  idx_t   istep = 0;
  double  time  = 0.0;
  double  scale = 0.0;

  globdat.find(istep, Globdat::TIME_STEP);
  globdat.find(time,  Globdat::TIME);

  const double  args[2] = { (double) istep, time };

  Matrix  jumps(ndof, (idx_t) ties_.size());

  jumps = 0.0;

  for (idx_t i = 0; i < (idx_t) ties_.size(); i++)
  {
    FuncArray  funcs = ties_[i].jump;

    try
    {
      FuncUtils::resolve(funcs, globdat);

      for (idx_t j = 0; j < funcs.size(); j++)
      {
        jumps(j, i) = funcs[j]->getValue(args);
        scale       = jem::max(scale, std::fabs(jumps(j, i)));
      }
    }
    catch (jem::Exception& ex)
    {
      ex.setContext(getContext() + ", constraint `" + ties_[i].name + "'");
      throw;
    }
  }

  for (const auto& r : system.rows)
  {
    scale = jem::max(scale, std::fabs(r.second.rval));
  }

  // The equations u_a - H u_b = L

  for (idx_t i = 0; i < (idx_t) pairs_.size(); i++)
  {
    const Pair_&  p   = pairs_[i];
    const Tie_&   tie = ties_[p.tie];

    for (idx_t j = 0; j < ndof; j++)
    {
      const idx_t  idof = pairDofsA_(j, i);

      if (idof < 0)
      {
        continue;
      }

      std::map<idx_t, double>  eq;

      eq[idof] = 1.0;

      if (j < nvec)
      {
        for (idx_t k = 0; k < nvec; k++)
        {
          eq[pairDofsB_(k, i)] -= tie.H(j, k);
        }
      }
      else
      {
        eq[pairDofsB_(j, i)] -= 1.0;
      }

      const double  rest = system.add(eq, jumps(j, p.tie), idof, false);

      if (std::fabs(rest) > CONFLICT_TOL * scale)
      {
        throw IllegalInputException(
          getContext() + ", constraint `" + tie.name + "'",
          String::format(
            "the tie between the nodes %d and %d for dof `%s' contradicts "
            "the other constraints (difference %g)",
            nodes_.getNodeID(p.a), nodes_.getNodeID(p.b),
            (j < nvec) ? dofNames_[j] : scalarNames_[j - nvec], rest
          )
        );
      }
    }
  }
}


//-----------------------------------------------------------------------
//   getRow_, setRow_
//-----------------------------------------------------------------------


PeriodicityConstraintsModel::Row_ PeriodicityConstraintsModel::getRow_

  (idx_t  idof) const

{
  const idx_t  n = cons_->masterDofCount(idof);

  IdxVector  jdofs(n);
  Vector     coeffs(n);
  Row_       row;

  row.rval = 0.0;

  cons_->getConstraint(row.rval, jdofs, coeffs, idof);

  for (idx_t k = 0; k < n; k++)
  {
    row.masters[jdofs[k]] += coeffs[k];
  }

  return row;
}


void PeriodicityConstraintsModel::setRow_

  (idx_t        idof,
   const Row_&  row)

{
  IdxVector  jdofs((idx_t) row.masters.size());
  Vector     coeffs(jdofs.size());
  idx_t      k = 0;

  for (const auto& m : row.masters)
  {
    jdofs[k]    = m.first;
    coeffs[k++] = m.second;
  }

  cons_->addConstraint(idof, row.rval, jdofs, coeffs);
}


//-----------------------------------------------------------------------
//   isReplaced_
//-----------------------------------------------------------------------

/** True for a tie to the same DOF of other nodes in the same cluster. The
 *  relation between these nodes follows from the ties of this model.
 */

bool PeriodicityConstraintsModel::isReplaced_

  (idx_t        idof,
   const Row_&  row) const

{
  const auto  slave = tiedDofs_.find(idof);

  if (slave == tiedDofs_.end() || row.masters.empty())
  {
    return false;
  }

  for (const auto& m : row.masters)
  {
    const auto  master = tiedDofs_.find(m.first);

    if (master == tiedDofs_.end()                          ||
        master->second.cluster != slave->second.cluster ||
        master->second.type    != slave->second.type)
    {
      return false;
    }
  }

  return true;
}


//-----------------------------------------------------------------------
//   makeNew
//-----------------------------------------------------------------------


Ref<Model> PeriodicityConstraintsModel::makeNew

  (const String&      name,
   const Properties&  conf,
   const Properties&  props,
   const Properties&  globdat)

{
  return newInstance<Self>(name);
}


//=======================================================================
//   related functions
//=======================================================================

//-----------------------------------------------------------------------
//   declarePeriodicityConstraintsModel
//-----------------------------------------------------------------------


void declarePeriodicityConstraintsModel ()
{
  jive::model::ModelFactory::declare(PeriodicityConstraintsModel::TYPE_NAME,
                                     PeriodicityConstraintsModel::makeNew);
}
