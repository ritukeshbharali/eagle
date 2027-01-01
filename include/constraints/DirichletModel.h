/*
 *  This class implements a model for setting Dirichlet
 *  boundary conditions for certain group of nodes. It
 *  must be included after the FE Model in *.pro file.
 *  The step size set in this model may be modified by
 *  any module that throws the action
 *  SolverNames::SET_STEP_SIZE.
 *
 *  Author: F.P. van der Meer, f.p.vandermeer@tudelft.nl
 *          R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: May 2010
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file DirichletModel.h
 *  @brief Prescribed values (Dirichlet conditions) on node groups,
 *         applied in increments.
 *
 *  For node group i, DOF type `dofs[i]` gets the value
 *
 *    u = factors[i] * total,
 *
 *  where `total` grows by `stepSize` in every step (Actions::ADVANCE)
 *  and is stored on Actions::COMMIT. A stepping module can change the
 *  step size with XActions::SET_STEP_SIZE (AdaptiveSteppingModule does so
 *  whenever its increment changes, so its increment replaces the
 *  `stepSize` given here).
 *
 *  The model must come after the finite element model in the `.pro`
 *  file.
 *
 *  Author: F.P. van der Meer, f.p.vandermeer@tudelft.nl
 *          R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: May 2010
 *
 *  Usage:
 *
 *  @code
 *    model =
 *       {
 *        type       = "Dirichlet";
 *        nodeGroups = [ "TopNodes" ];   // one entry per condition
 *        dofs       = [ "dy" ];         // same length as nodeGroups
 *        factors    = [ -1. ];          // same length as nodeGroups
 *        stepSize   = 0.001;
 *       };
 *  @endcode
 *
 *  Updates (when, what and who)
 *     - [28 March 2022]
 */

#ifndef DIRICHLET_MODEL_H
#define DIRICHLET_MODEL_H

/* Include jem and jive headers */

#include <jem/base/Array.h>
#include <jem/util/Properties.h>
#include <jive/fem/NodeGroup.h>
#include <jive/model/Actions.h>
#include <jive/model/Model.h>
#include <jive/model/ModelFactory.h>
#include <jive/util/Assignable.h>
#include <jive/util/Constraints.h>
#include <jive/util/XDofSpace.h>

using namespace jem;

using jem::util::Properties;

using jive::Vector;
using jive::IdxVector;
using jive::StringVector;
using jive::fem::NodeSet;
using jive::fem::NodeGroup;
using jive::model::Model;
using jive::util::Assignable;
using jive::util::Constraints;
using jive::util::XDofSpace;


//=======================================================================
//   class DirichletModel
//=======================================================================

/**
 * @brief Prescribes incrementally growing values on DOFs of node
 *        groups. See the description of this file.
 */

class DirichletModel : public Model
{
 public:

  typedef Model             Super;  ///< Base class
  typedef DirichletModel    Self;   ///< This class

  static const char*        TYPE_NAME;        ///< "Dirichlet"
  static const char*        NODE_GROUP_PROP;  ///< "nodeGroups": node group names
  static const char*        DOFS_PROP;        ///< "dofs": DOF type per group
  static const char*        FACTORS_PROP;     ///< "factors": factor per group
  static const char*        STEP_SIZE_PROP;   ///< "stepSize": increment of total per step

  /**
   * @brief Constructor; the input is read by configure().
   *
   * @param name     Name of the model
   * @param conf     Actually used configuration (output)
   * @param props    User input
   * @param globdat  Global data container
   */
  DirichletModel

    (const String&           name,
     const Properties&       conf,
     const Properties&       props,
     const Properties&       globdat);

  /**
   * @brief Read `nodeGroups`, `dofs`, `factors` and `stepSize`.
   *
   * @throws jem::IllegalInputException if the lengths of the three
   *         arrays differ
   */
  virtual void              configure

    (const Properties&       props,
     const Properties&       globdat);

  /**
   * @brief Write the configuration.
   */
  virtual void              getConfig

    (const Properties&       props,
     const Properties&       globdat)      const;

  /**
   * @brief Handle INIT, GET_CONSTRAINTS, COMMIT, ADVANCE and
   *        XActions::SET_STEP_SIZE.
   *
   * @return true if the action was handled
   */
  virtual bool              takeAction

    (const String&           action,
     const Properties&       params,
     const Properties&       globdat);


 protected:

  virtual                  ~DirichletModel();

 private:

  /// @brief Find the nodes, DOF space and constraints.
  void                      init_

    (const Properties&       globdat);

  /// @brief Set total_ = total0_ + stepSize_.
  void                      advance_

    (const Properties&       globdat);

  /**
   * @brief Constrain each DOF of each group to factor * total_.
   *
   * @throws jem::IllegalInputException for an unknown DOF type or a
   *         node without that DOF
   */
  void                      applyConstraints_

    (const Properties&       params,
     const Properties&       globdat);

  /// @brief Store the converged total: total0_ = total_.
  void                      commit_

    (const Properties&       params,
     const Properties&       globdat);

  /// @brief Take the step size XProps::STEP_SIZE from @p params.
  void                      setStepSize_

    (const Properties&       params);


 private:

  StringVector              nodeGroups_;  ///< Node group names
  StringVector              dofTypes_;    ///< DOF type per group
  Vector                    factors_;     ///< Factor per group

  Assignable<NodeSet>       nodes_;       ///< All nodes
  Ref<XDofSpace>            dofs_;        ///< DOF space
  Ref<Constraints>          cons_;        ///< Constraints of dofs_

  int                       ngroups_;     ///< Number of node groups

  double                    stepSize_;    ///< Increment of total_ per step
  double                    total0_;      ///< Last committed total
  double                    total_;       ///< Current total

};

#endif
