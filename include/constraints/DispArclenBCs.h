/*
 *  Copyright (C) 2009 TU Delft. All rights reserved.
 *
 *  This class implements a model to define imposed displacements
 *  on certain node groups in a computation with displacement control
 *  and arclength control. It is used as a child of class
 *  DispArclenModel and is able to switch between the two different
 *  strategies. Multiple u=0 boundaries can be defined, and 1 with
 *  prescribed nonzero displacements. For this loaded boundary, the
 *  boundary conditions are adapted when switching. Under displacement
 *  control, displacement values are applied directly, under arclength
 *  control, all nodes are tied to one master node on the boundary and
 *  a force is applied to this master node. This way we can have a
 *  unit force vector, and a load scale, which is required for the
 *  arclength solution strategy.
 *
 *  Authors:
 *
 *   Vinh Phu Nguyen, V.P.Nguyen@tudelft.nl
 *   Frans van der Meer, F.P.vanderMeer@tudelft.nl
 *
 *  Date:
 *
 *   27 February 2009
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file DispArclenBCs.h
 *  @brief Boundary conditions of DispArclenModel: prescribed
 *         displacements (displacement control) or a tied, loaded master
 *         DOF (arc-length control).
 *
 *  Imposed displacements on node groups in a computation with
 *  displacement control and arc-length control. It is used as a member
 *  of DispArclenModel and switches between the two strategies. Multiple
 *  u = 0 boundaries can be defined, and one with prescribed nonzero
 *  displacements. For this loaded boundary, the boundary conditions are
 *  adapted when switching. Under displacement control, displacement
 *  values are applied directly; under arc-length control, all nodes are
 *  tied to one master node on the boundary and a force is applied to
 *  this master node. This way there is a unit force vector and a load
 *  scale, as required by the arc-length solution strategy.
 *
 *  Properties (the `constraints` block of DispArclenModel):
 *
 *  | Property     | Meaning                                              |
 *  |--------------|------------------------------------------------------|
 *  | `nodeGroups` | node groups with a boundary condition                |
 *  | `dofs`       | DOF type of each node group (same length)            |
 *  | `loaded`     | index of the loaded node group; the others get u = 0 |
 *  | `imaster`    | optional one-node group: the master node (default: the first node of the loaded group; in a parallel run the one with the lowest number) |
 *  | `loads`      | PointLoadModel properties, used when `loaded` < 0    |
 *
 *  Authors: V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *           F.P. van der Meer, F.P.vanderMeer@tudelft.nl
 *  Date: 27 February 2009
 *
 *  Updates (when, what and who)
 *     - [12 December 2026] Ported to eagle with FlexArclenModule: the
 *       unused `undoIncrement` was removed. (RB)
 *     - [19 December 2026] Parallel runs: the displacement, the load
 *       scale and the unit load are the same on all processes; point
 *       loads (`loads`) are applied by the owner of a node. (RB)
 */

#ifndef DISP_CONTROL_BCS_H
#define DISP_CONTROL_BCS_H


#include <jem/base/array/utilities.h>
#include <jem/base/array/select.h>
#include <jem/base/System.h>
#include <jem/util/Properties.h>
#include <jem/base/Error.h>

#include <jive/fem/NodeGroup.h>
#include <jive/model/Actions.h>
#include <jive/model/StateVector.h>
#include <jive/model/PointLoadModel.h>
#include <jive/mp/ItemMask.h>
#include <jem/mp/Context.h>
#include <jive/util/Assignable.h>

namespace jive
{
namespace util
{
class Constraints;
class XDofSpace;
}
}

using namespace jem;

using jem::Error;
using jem::util::Properties;
using jem::io::endl;
using jive::Vector;
using jive::IdxVector;
using jive::StringVector;
using jive::fem::NodeGroup;
using jive::fem::NodeSet;
using jive::model::StateVector;
using jive::model::PointLoadModel;
using jive::util::Assignable;
using jive::util::Constraints;
using jive::util::XDofSpace;

//=======================================================================
//     class DispArclenBCs
//=======================================================================

/**
 * @brief Boundary conditions of DispArclenModel. See the description of
 *        this file.
 *
 * Under displacement control the loaded DOFs get the value `dispVal_`;
 * under arc-length control they are tied to the master DOF, which gets
 * the unit load. The load scale is the sum of the internal forces of
 * the loaded DOFs (stored in every assembly).
 *
 * In a parallel run the displacement, the load scale and the increments
 * are the same on all processes. The loaded node group must not be cut:
 * a process has all of its nodes or none. This is always so for one node;
 * for larger groups, tie the nodes to each other in the NodeConstraints
 * of the input file, so that the PartitionModule keeps them together.
 */

class DispArclenBCs : public Object
{
 public:

  typedef DispArclenBCs Self;                ///< This class

  static const char*         TYPE_NAME;      ///< "DispControl" (not registered)
  static const char*         NODES_PROP;     ///< "nodeGroups"
  static const char*         MGROUP_PROP;    ///< "imaster"
  static const char*         DOF_PROP;       ///< "dofs"
  static const char*         LOADED_PROP;    ///< "loaded"
  static const char*         LOAD_PROP;      ///< "loads"

  /// @brief Constructor; no loaded node group yet.
  DispArclenBCs ();

  /// @brief Read the properties listed in the description of this file.
  virtual void         configure

    ( const Properties&   myProps,
      const Properties&   globdat );

  /// @brief Write the properties.
  virtual void         getConfig

    ( const Properties&   myConf,
      const Properties&   globdat )      const;

  /**
   * @brief Switch to displacement control: remove the ties of the
   *        loaded DOFs. After a rejected step, prescribe the current
   *        displacement (XActions::TEMPORARY) or the old one plus the
   *        increment.
   */
  void                 toDispControl

    ( const Properties&  params,
      const Properties&  globdat );

  /// @brief Add the u = 0 constraints and find the master DOF.
  void                 initConstraints

    ( const Properties&   globdat );

  /// @brief Set the initial displacement of the loaded DOFs.
  void                 setInitVal

    ( const double        initDisp );

  /**
   * @brief Switch to arc-length control: tie the loaded DOFs to the
   *        master DOF. Sets "OldLoadScale" in @p params.
   */
  void                 toArclControl

    ( const Properties&  params,
      const Properties&  globdat );

  /// @brief Prescribe the displacement of the loaded DOFs.
  void                 applyConstraints

    ( const Properties&  params,
      const Properties&  globdat );

  /// @brief Set the unit load (1 on the master DOF, or the PointLoadModel load).
  void                 getUnitLoad

    ( const Properties&  params,
      const Properties&  globdat );

  /// @brief Store the sum of the internal forces of the loaded DOFs as the load scale.
  void                 storeLoadScale

    ( const Properties&   globdat,
      const Vector&       fint );

  /// @brief Store the converged displacement and load scale.
  void                 commit

    ( const Properties&  globdat );

  /// @brief Add the displacement increment, if the last step was accepted.
  void                 advance

    ( const Properties&  globdat );

  /// @brief Return the displacement increment of the master DOF in this step.
  double               getLastDispIncr

    ( const Properties&   globdat )      const;

  /// @brief Return the loaded DOFs (the master DOF).
  idx_t                getLoadedDofs

    ( IdxVector&          idofs )        const;

  /// @brief Multiply the displacement increment by @p reduction and return it.
  double               reduceDispIncr

    ( const double        reduction );

  /// @brief Set the displacement of the loaded DOFs.
  inline  void         setDispValue

    ( const double        amount );

  /// @brief Set the load scale (only with a PointLoadModel).
  inline  void         setLoadScale

    ( const double        amount );

  /// @brief Set the displacement increment.
  inline  void         setDispIncr

    ( const double        val );

  /// @brief Return the load scale.
  inline double        getLoadScale ()  const;

  /// @brief Return the converged load scale.
  inline double        getLoadScale0()  const;

  /// @brief Return the displacement of the loaded DOFs.
  inline double        getDispValue ()  const;

  /// @brief Return the displacement increment.
  inline double        getDispIncr  ()  const;

 protected:

  virtual              ~DispArclenBCs ();

 private:

  /// @brief True if this process has the master DOF and owns it.
  bool                 ownsMaster_   () const;

  /// @brief Displacement of the master DOF, on all processes (collective).
  double               getMasterDisp_

    ( const Properties&   globdat )      const;

 private:

  Ref<jem::mp::Context>   mpx_;         ///< MPI context
  Ref<jive::mp::ItemMask> mask_;        ///< Nodes owned by this process

  Ref<PointLoadModel>     loadBC_;   ///< Point loads, used if loaded_ < 0; otherwise NIL
  Assignable<NodeSet>     nodes_;    ///< Nodes of the mesh

  String                  mgroup_;  ///< Name of the master node group (`imaster`)
  Ref<XDofSpace>          dofs_;    ///< DOF space of the nodes
  Ref<Constraints>        cons_;    ///< Constraints of the DOFs

  idx_t                   master_;      ///< Master DOF, -1 if not on this process
  idx_t                   masterNode_;  ///< Master node, -1 if not on this process

  double                  dispIncr_;    ///< Increment of the displacement (of the load scale if loaded_ < 0)
  double                  dispVal_;     ///< Displacement of the loaded DOFs
  double                  dispVal0_;    ///< Displacement in the last converged step
  double                  loadScale_;   ///< Load scale
  double                  loadScale0_;  ///< Load scale in the last converged step

  idx_t                   ngroups_;  ///< Number of node groups

  // The following members are constant input variables, with
  // nodeGroups_.size() == dofTypes_.size() and loaded_ < nodeGroups_.size()

  StringVector            nodeGroups_;  ///< Node groups with a boundary condition
  StringVector            dofTypes_;    ///< DOF type of each node group
  idx_t                   loaded_;      ///< Index of the loaded node group; < 0: use `loads`
};

// ======================================================
//     implementation of inline functions
// ======================================================


inline void DispArclenBCs::setDispValue

  ( const double amount )
{
  if ( loaded_ >= 0 ) dispVal_ = amount;
}

inline void DispArclenBCs::setLoadScale

  ( const double amount )
{
  if ( loadBC_ != NIL ) loadScale_ = amount;
}

inline void DispArclenBCs::setDispIncr

  ( const double val )
{
  dispIncr_ = val;
}

inline double DispArclenBCs::getLoadScale  () const
{
  return loadScale_;
}

inline double DispArclenBCs::getLoadScale0 () const
{
  return loadScale0_;
}

inline double DispArclenBCs::getDispValue  () const
{
  return dispVal_;
}

inline double DispArclenBCs::getDispIncr   () const
{
  return dispIncr_;
}

#endif



