/*
 *  Model that prints averaged load-displacement data for node group or
 *  nodes to file
 *
 *  Data is computed for GET_MATRIX0 and GET_INT_VECTOR
 *          and printed for CHECK_COMMIT
 *
 *  Author: F.P. van der Meer (FPM)
 *  Date: 29 January 2008
 *
 *  Modified:
 *   VP Nguyen: add evalMasterDofs(fint,cons_) so that when the nodes on which
 *   external forces are applied are master nodes, their internal forces are
 *   correctly defined.
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file LodiModel.h
 *  @brief Model that collects the load and the average displacement of
 *         a set of nodes (load-displacement curves).
 *
 *  For each DOF type, the model sums the internal force and averages
 *  the displacement over the chosen nodes. It does this whenever the
 *  internal force is computed (Actions::GET_MATRIX0 and
 *  Actions::GET_INT_VECTOR) and stores the results as the vectors
 *  `load` and `disp` in the variables of the model (`var.<name>`), so
 *  that Sample and Graph modules can use them, for example as
 *  `model.model.lodi.disp[0]`.
 *
 *  On Actions::COMMIT, if `file` is given, one line is written: the
 *  time (if Globdat::TIME is set), then `disp load` for each DOF type.
 *  Only process 0 writes the file.
 *
 *  Author: F.P. van der Meer (29 January 2008).
 *  Modified: V.P. Nguyen added `evalMasterDof`, so that the internal
 *  force of master DOFs includes that of their slave DOFs.
 *
 *  Usage:
 *
 *  @code
 *    lodi =
 *    {
 *      type  = "Lodi";
 *      group = "RightNodes";    // node group, or
 *   // nodes = [ 1, 2, 3 ];     // node IDs (not both)
 *      file  = "lodi.dat";      // optional output file
 *      evalMasterDof = false;   // optional
 *    };
 *  @endcode
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 *     - [19 December 2026] Parallel runs: correct load and
 *       displacement if nodes of the group are on the border of two
 *       processes. (RB)
 */

#ifndef LODI_MODEL_H
#define LODI_MODEL_H

#include <jem/io/PrintWriter.h>
#include <jem/io/FileWriter.h>
#include <jem/base/array/select.h>
#include <jem/base/array/utilities.h>
#include <jem/base/System.h>
#include <jem/util/Properties.h>
#include <jem/mp/utilities.h>

#include <jive/util/Globdat.h>
#include <jive/util/ItemSet.h>
#include <jive/util/DofSpace.h>
#include <jive/util/Constraints.h>
#include <jive/util/Assignable.h>
#include <jive/mp/Globdat.h>
#include <jive/mp/ItemMask.h>
#include <jive/model/Model.h>
#include <jive/model/ModelFactory.h>
#include <jive/fem/ElementSet.h>
#include <jive/fem/NodeGroup.h>

using namespace jem;
using jem::io::endl;

using jem::util::Properties;
using jem::io::PrintWriter;
using jem::io::FileWriter;
using jem::mp::allsum;
using jem::mp::Context;
using jive::Vector;
using jive::IdxVector;
using jive::IdxMatrix;
using jive::StringVector;
using jive::util::DofSpace;
using jive::util::Assignable;
using jive::util::evalMasterDofs;
using jive::util::Constraints;
using jive::model::Model;
using jive::fem::NodeSet;
using jive::fem::NodeGroup;
using jive::fem::ElementSet;


//=======================================================================
//   class LodiModel
//=======================================================================

/**
 * @brief Computes the load and average displacement of a group of
 *        nodes, and optionally writes them to a file.
 *
 * See the description of this file for the input properties.
 */

class LodiModel : public Model
{
 public:

  static const char*        TYPE_NAME;  ///< "Lodi"
  static const char*        NODES;      ///< "nodes": node IDs
  static const char*        GROUP;      ///< "group": node group name
  static const char*        FILE_NAME;  ///< "file": output file name


  /**
   * @brief Constructor; finds the elements, nodes, DOFs and
   *        constraints.
   *
   * @param name     Name of the model
   * @param conf     Actually used configuration (output)
   * @param props    User input
   * @param globdat  Global data container
   */
  LodiModel

    (const String&           name,
     const Properties&       conf,
     const Properties&       props,
     const Properties&       globdat);

  /**
   * @brief Read the nodes (or group), `file` and `evalMasterDof`.
   *
   * Nodes owned by another process are dropped.
   */
  virtual void              configure

    (const Properties&       props,
     const Properties&       globdat);

  /**
   * @brief Write the configuration (only `evalMasterDof`).
   */
  virtual void              getConfig

    (const Properties&       conf,
     const Properties&       globdat)      const;

  /**
   * @brief Handle GET_MATRIX0 / GET_INT_VECTOR (compute load and
   *        displacement) and COMMIT (write a line to the file).
   *
   * @return true if the action was handled
   */
  virtual bool              takeAction

    (const String&           action,
     const Properties&       params,
     const Properties&       globdat);


 protected:

  virtual                  ~LodiModel();


 private:

  Ref<Context>              mpx_;            ///< MPI context
  Ref<DofSpace>             dofs_;           ///< DOF space of the nodes
  Ref<Constraints>          cons_;           ///< Constraints (for evalMasterDof_)
  Ref<PrintWriter>          out_;            ///< Output file (process 0 only)
  Assignable<ElementSet>    elems_;          ///< All elements
  Assignable<NodeSet>       nodes_;          ///< All nodes

  IdxVector                 inodes_;         ///< Indices of the chosen nodes
  jive::BoolVector         owned_;       ///< Nodes owned by this process
  IdxMatrix                 idofs_;          ///< DOF indices, (DOF type, node)

  idx_t                     nn_;             ///< Number of chosen nodes on this process
  idx_t                     ndof_;           ///< Number of DOF types

  String                    file_;           ///< Output file name

  bool                      toFile_;         ///< Write to file_ on COMMIT
  bool                      evalMasterDof_;  ///< Add slave forces to master DOFs
};

#endif
