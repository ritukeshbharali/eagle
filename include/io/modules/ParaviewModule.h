
/** @file ParaviewModule.h
 *  @brief Implements module to write VTK files in parallel.
 *
 *  This class implements a module to write VTK output
 *  (*.vtu files) in parallel. Every process prints the
 *  mesh and data it owns. Solution vector (STATE) is
 *  printed as a default choice. User can request other
 *  data such as stress, strain etc. Two types of data
 *  may be obtained (i) nodal, and (ii) element. Nodal
 *  data performs a nodal averaging and is continuous
 *  (smoothened). Element data is averaged over the
 *  integration points (since VTK CellData allows only
 *  one value per cell).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 25 March 2022
 *
 *  NOTE: This module must be included after the solver
 *  module in the *.pro file. Data is printed every
 *  `printInterval` step(s), and only for accepted
 *  solutions (`var.accepted`).
 *
 *  Output: `<fileName>_p<rank>_<step>.vtu` per process and
 *  step, and `<fileName>.pvd`, which lists them. The time stamp
 *  of each entry is Globdat::OLD_TIME, or the step number if that
 *  is not set.
 *
 *  Updates (when, what and who)
 *  - [28 March 2022] throws an IllegalInput exception
 *       when dataType_ is not nodes or elems. (RB)
 *  - [18 June 2022] ignores solution fields defined on
 *    dummy nodes, the solution fields are printed per
 *    components instead of the component wise merged
 *    style. Solution fields on the dummy nodes may be
 *    extracted as PointData or CellData. (RB)
 *     - [19 December 2026] Parallel runs: process 0 writes one `.pvd`
 *       file with the parts of all processes; processes without
 *       elements of the group write an empty part. (RB)
 */


#ifndef PARAVIEW_MODULE_H
#define PARAVIEW_MODULE_H

/* Include jem and jive headers */

#include <jive/app/Module.h>
#include <jive/fem/ElementGroup.h>
#include <jive/util/Assignable.h>
#include <jem/mp/utilities.h>
#include <jive/mp/Globdat.h>
#include <jem/util/ArrayBuffer.h>

#include <map>


namespace jem
{
namespace io
{
class PrintWriter;
}
}

namespace jive
{
namespace util
{
class XTable;
class XDofSpace;
}
}

using namespace jem;
using jem::String;
using jem::io::PrintWriter;
using jem::util::Properties;
using jem::mp::Context;

using jive::app::Module;
using jive::fem::NodeSet;
using jive::fem::ElementSet;
using jive::fem::ElementGroup;
using jive::util::Assignable;
using jive::util::XTable;
using jive::util::XDofSpace;
using jive::IdxVector;
using jive::StringVector;
using jem::util::ArrayBuffer;



//=======================================================================
//   typedefs
//=======================================================================

// Some handy aliases to avoid some typing

typedef ElementSet              ElemSet;    ///< Element set
typedef ElementGroup            ElemGroup;  ///< Element group


//=======================================================================
//   class ParaviewModule
//=======================================================================

/** @brief
 *  The \c ParaviewModule class writes vtk files for post-processing
 *  simulation data in Paraview, MayaVi or VisIt.
 *
 *  Below is an example how \c ParaviewModule may be used:
 *
 *  \code
 *  vtk = "Paraview"
 *    {
 *       fileName = "$(CASE_NAME)_out";
 *       elements = "DomainElems";       // element group to write
 *       printInterval = 1;
 *       pointData  = ["stress","strain"];  // tables averaged to nodes
 *       cellData  = ["stress","strain"];   // tables averaged per element
 *    };
 *  \endcode
 *
 *  The names in `pointData` and `cellData` are table names that the
 *  models provide through Actions::GET_TABLE.
 */

class ParaviewModule : public Module
{
 public:

  typedef ParaviewModule    Self;   ///< This class
  typedef Module            Super;  ///< Base class

  static const char*        FILENAME_PROP;        ///< "fileName": output file prefix
  static const char*        PRINT_INTERVAL_PROP;  ///< "printInterval": write every n steps
  static const char*        POINT_DATA_PROP;      ///< "pointData": nodal tables
  static const char*        CELL_DATA_PROP;       ///< "cellData": element tables

  /**
   * @brief Constructor.
   *
   * @param name  Name of the module (its path in the input file)
   */
  explicit                  ParaviewModule

    (const String&           name = "vtk");

  /**
   * @brief Find the element group, nodes and DOFs, and build the
   *        mapping to VTK cells and points.
   *
   * @return OK
   */
  virtual Status            init

    (const Properties&       conf,
     const Properties&       props,
     const Properties&       globdat);

  /**
   * @brief Write the `.vtu` file of this step and rewrite the `.pvd`
   *        file, if this step is due and the solution was accepted.
   *        In a parallel run each process writes a `.vtu` file, and
   *        process 0 writes the `.pvd` file, which lists all of them.
   *
   * @return OK
   */
  virtual Status            run

    (const Properties&       globdat);

  /// @brief Nothing to do.
  virtual void              shutdown

    (const Properties&       globdat);

  /// @brief Read `fileName`, `printInterval`, `pointData` and `cellData`.
  virtual void              configure

    (const Properties&       props,
     const Properties&       globdat);

  /// @brief Write the configuration.
  virtual void              getConfig

    (const Properties&       props,
     const Properties&       globdat)        const;

  /// @brief Factory function for the jive ModuleFactory.
  static Ref<Module>        makeNew

    (const String&           name,
     const Properties&       conf,
     const Properties&       props,
     const Properties&       globdat);

 protected:

  virtual                  ~ParaviewModule();

 private:

  // Write PVD file

  /// @brief Write the XML header of the `.pvd` file.
  void                     writePVDHeader_(Ref<PrintWriter>  pvdWriter);
  /// @brief Close the XML elements of the `.pvd` file.
  void                     writePVDClosure_(Ref<PrintWriter>  pvdWriter);

  /// @brief Write one `<DataSet>` entry (file name, part and time) to the
  ///        `.pvd` file.
  void                     writePVDTimeStamp_(Ref<PrintWriter>  pvdWriter,
      const String&     iFileName,
      int               iPart,
      const double&     iTime);

  // Write VTU file

  /// @brief Write the XML header of a `.vtu` file.
  void                     writeVTUHeader_(Ref<PrintWriter>  vtuWriter);
  /// @brief Close the XML elements of a `.vtu` file.
  void                     writeVTUClosure_(Ref<PrintWriter>  vtuWriter);

  // Write FE information

  /// @brief Write the points and cells of the element group.
  void                     writeMesh_(Ref<PrintWriter>  vtuWriter);

  /// @brief Write the solution, one PointData array per DOF type.
  void                     writeState_(Ref<PrintWriter>  vtuWriter,
                                       const Properties& globdat);

  // Write tabular data

  /**
   * @brief Write the columns of a table as one data array.
   *
   * @param vtuWriter  Output file
   * @param table      Table (nodes or elements)
   * @param tname      Name of the data array
   * @param irows      Rows of the table to write, in VTK order
   */
  void                     writeTable_(Ref<PrintWriter>  vtuWriter,
                                       Ref<XTable>       table,
                                       const String&     tname,
                                       const IdxVector&  irows);

 private:

  Ref<Context>             mpx_;          ///< MPI context

  String                   fileName_;     ///< Output file prefix

  int                      rank_;         ///< Mesh rank (1, 2 or 3)

  // Mesh details

  Assignable<ElemGroup>    egroup_;       ///< Element group to write
  Assignable<ElemSet>      elems_;        ///< All elements
  Assignable<NodeSet>      nodes_;        ///< All nodes
  IdxVector                inodes_;       ///< Global node indices (sorted)
  IdxVector                ielems_;       ///< Global element indices
  IdxVector                localNode_;    ///< Global node -> VTK point index
  int                      elemCount_;    ///< Number of elements written
  int                      nodeCount_;    ///< Number of nodes written

  // Element mapping to VTK format

  int                      nVtxPerElem_;  ///< Nodes per VTK cell
  IdxVector                vtxNodes_;     ///< Element nodes in VTK order
  int                      vtkCellCode_;  ///< VTK cell type
  int                      nodesPerElem_; ///< Nodes per jive element

  // Dofspace details

  Ref<XDofSpace>           dofs_;         ///< DOF space
  StringVector             dofNames_;     ///< DOF type names
  IdxVector                dofTypes_;     ///< DOF type indices
  idx_t                    dofTypeCount_; ///< Number of DOF types

  // Printing request details

  int                      interval_;     ///< Write every interval_ steps
  StringVector             pointData_;    ///< Nodal tables to write
  StringVector             cellData_;     ///< Element tables to write

  ArrayBuffer<double>      timeStamps_;   ///< Times of the written steps (.pvd)
  ArrayBuffer<double>      stepStamps_;   ///< Written step numbers (.pvd)

};


#endif
