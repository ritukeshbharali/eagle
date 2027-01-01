/** @file PeriodicityConstraintsModel.h
 *  @brief Ties two node groups by u_a = H u_b + L: periodic boundary
 *         conditions, cyclic symmetry, or a general linear relation.
 *
 *  Usage:
 *
 *  @code
 *    ties = "PeriodicityConstraints"
 *    {
 *      dofs        = [ "ux", "uy" ];       // vector DOFs (default: ux, uy, uz)
 *      scalarDofs  = [ "phi" ];            // tied by phi_a = phi_b (default: none)
 *      tolerance   = 1.e-6;                // node matching, relative to the
 *                                          // size of the two groups
 *      constraints = [ "lr", "sector" ];   // names of the blocks below
 *
 *      lr = "Periodic"                     // H = I
 *      {
 *        slaveNodes  = "RightNodes";       // a
 *        masterNodes = "LeftNodes";        // b
 *        L           = [ "1.e-3 * t", "0." ];  // numbers or f(i, t); default 0
 *      };
 *
 *      sector = "Cyclic"                   // H = rotation from b to a
 *      {
 *        slaveNodes  = "UpperNodes";
 *        masterNodes = "LowerNodes";
 *        sectors     = 12;                 // or: angle = 30.; (degrees)
 *        center      = [ 0., 0. ];         // default: the origin
 *        axis        = [ 0., 0., 1. ];     // only in 3D; default: z
 *      };
 *
 *      // other = "Linear"                 // any H, for example antiperiodic
 *      // {
 *      //   slaveNodes  = "RightNodes";
 *      //   masterNodes = "LeftNodes";
 *      //   H           = [ -1., 0., 0., -1. ];   // row by row
 *      //   positionMap = [ 1., 0., 0., 1. ];     // Q; default: identity
 *      // };
 *    };
 *  @endcode
 *
 *  The model must come after the finite element model, and after all other
 *  models that set constraints (e.g. Dirichlet).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [29 December 2026] Created. (RB)
 */

#ifndef PERIODICITY_CONSTRAINTS_MODEL_H
#define PERIODICITY_CONSTRAINTS_MODEL_H

#include <map>
#include <vector>

#include <jem/base/Array.h>
#include <jem/numeric/func/Function.h>
#include <jem/util/Properties.h>
#include <jive/Array.h>
#include <jive/fem/NodeSet.h>
#include <jive/model/Model.h>
#include <jive/util/Assignable.h>
#include <jive/util/Constraints.h>
#include <jive/util/XDofSpace.h>

using jem::idx_t;


//=======================================================================
//   class PeriodicityConstraintsModel
//=======================================================================

/**
 * @brief Linear multi-point constraints between matching node groups.
 *
 * @par Constraints
 * Each slave node a is tied to the master node b at the matching position:
 * \f[
 *   \boldsymbol{u}_a = \mathbf{H} \, \boldsymbol{u}_b + \boldsymbol{L} ,
 *   \qquad
 *   \boldsymbol{x}_a = \mathbf{Q} \, (\boldsymbol{x}_b - \boldsymbol{c})
 *     + \boldsymbol{c} + \boldsymbol{t} .
 * \f]
 *
 * | Type       | H        | Q             | c        | t (default)          |
 * |------------|----------|---------------|----------|----------------------|
 * | `Periodic` | I        | I             | 0        | from the two groups  |
 * | `Cyclic`   | rotation | H             | `center` | 0                    |
 * | `Linear`   | `H`      | `positionMap` | 0        | from the two groups  |
 *
 * The property `translation` replaces the default t.
 *
 * @par Nodes in several constraints
 * The ties and the constraints already set by the input file and by other
 * models form one linear system, which is reduced by elimination. So a
 * node may be a slave of two groups (corners of a periodic cell), a
 * master may be prescribed, and a node on the axis of a cyclic sector may
 * be in both groups (it is then fixed, except along the axis). Redundant
 * equations are skipped; contradictory ones are an error. An existing tie
 * between the same DOF of two nodes that this model ties itself is
 * replaced: such ties can be put in the `.data` file to guide `mpart`.
 */

class PeriodicityConstraintsModel : public jive::model::Model
{
 public:

  typedef PeriodicityConstraintsModel  Self;   ///< This class
  typedef jive::model::Model        Super;  ///< Base class

  static const char*        TYPE_NAME;          ///< "PeriodicityConstraints"
  static const char*        DOFS_PROP;          ///< "dofs": vector DOFs, transformed by H
  static const char*        SCALAR_DOFS_PROP;   ///< "scalarDofs": DOFs tied with factor 1
  static const char*        TOLERANCE_PROP;     ///< "tolerance": relative tolerance for matching nodes
  static const char*        CONSTRAINTS_PROP;   ///< "constraints": names of the constraint blocks
  static const char*        TYPE_PROP;          ///< "type": Periodic, Cyclic or Linear
  static const char*        SLAVE_NODES_PROP;   ///< "slaveNodes": node group a
  static const char*        MASTER_NODES_PROP;  ///< "masterNodes": node group b
  static const char*        JUMP_PROP;          ///< "L": numbers or functions of i and t
  static const char*        TRANSLATION_PROP;   ///< "translation": t
  static const char*        ANGLE_PROP;         ///< "angle": rotation from b to a, in degrees
  static const char*        SECTORS_PROP;       ///< "sectors": angle = 360 / sectors
  static const char*        CENTER_PROP;        ///< "center": point on the axis
  static const char*        AXIS_PROP;          ///< "axis": rotation axis (3D)
  static const char*        MATRIX_PROP;        ///< "H": row by row
  static const char*        POSITION_MAP_PROP;  ///< "positionMap": Q, row by row

  /// Constructor; the input is read by configure().
  explicit                  PeriodicityConstraintsModel

    (const jem::String&           name);

  /// Read the constraint blocks.
  virtual void              configure

    (const jem::util::Properties& props,
     const jem::util::Properties& globdat) override;

  virtual void              getConfig

    (const jem::util::Properties& conf,
     const jem::util::Properties& globdat) const override;

  /// Handle INIT (match the nodes), GET_CONSTRAINTS.
  virtual bool              takeAction

    (const jem::String&           action,
     const jem::util::Properties& params,
     const jem::util::Properties& globdat) override;

  /// Create the model (for the ModelFactory).
  static jem::Ref<Model>    makeNew

    (const jem::String&           name,
     const jem::util::Properties& conf,
     const jem::util::Properties& props,
     const jem::util::Properties& globdat);

 protected:

  virtual                  ~PeriodicityConstraintsModel ();

 private:

  typedef jem::Array<jem::Ref<jem::numeric::Function> >
                            FuncArray;

  /// One block of the input.
  struct                    Tie_
  {
    jem::String               name;
    jem::String               type;
    jem::String               slaves;
    jem::String               masters;

    jive::Matrix              H;
    jive::Matrix              Q;
    jive::Vector              center;
    jive::Vector              shift;       // t; empty: from the groups
    FuncArray                 jump;        // L; empty: zero

    double                    angle;       // Cyclic: degrees
    jive::Vector              axis;        // Cyclic, 3D: unit vector
  };

  /// A pair of matching nodes.
  struct                    Pair_
  {
    idx_t                     tie;         // index in ties_
    idx_t                     a;           // slave node
    idx_t                     b;           // master node
  };

  /// u = sum (coefficient * master) + rval
  struct                    Row_
  {
    std::map<idx_t, double>   masters;
    double                    rval;
  };

  /// A DOF of a tied node.
  struct                    TiedDof_
  {
    idx_t                     node;
    idx_t                     type;        // DOF type
    idx_t                     cluster;     // nodes tied to each other
  };

  typedef std::map<idx_t, Row_>  RowMap_;

  class                     System_;

  void                      readTie_

    (Tie_&                        tie,
     const jem::util::Properties& props,
     const jem::util::Properties& globdat) const;

  void                      init_

    (const jem::util::Properties& globdat);

  void                      matchNodes_

    (idx_t                        itie,
     const jem::util::Properties& globdat);

  void                      initDofs_       ();

  void                      applyConstraints_

    (const jem::util::Properties& globdat);

  void                      addTies_

    (System_&                     system,
     const jem::util::Properties& globdat) const;

  Row_                      getRow_         (idx_t idof) const;

  void                      setRow_

    (idx_t                        idof,
     const Row_&                  row);

  bool                      isReplaced_

    (idx_t                        idof,
     const Row_&                  row) const;

 private:

  jive::StringVector        dofNames_;
  jive::StringVector        scalarNames_;
  double                    tolerance_;
  std::vector<Tie_>         ties_;

  jive::util::Assignable<jive::fem::NodeSet>
                            nodes_;
  jem::Ref<jive::util::XDofSpace>
                            dofs_;
  jem::Ref<jive::util::Constraints>
                            cons_;

  std::vector<Pair_>        pairs_;
  jive::IdxMatrix           pairDofsA_;    // (dof, pair); -1 if not there
  jive::IdxMatrix           pairDofsB_;    // vector DOFs first, then scalars
  std::map<idx_t, TiedDof_> tiedDofs_;

  RowMap_                   external_;     // constraints set by others
  RowMap_                   own_;          // constraints set by this model
};

#endif
