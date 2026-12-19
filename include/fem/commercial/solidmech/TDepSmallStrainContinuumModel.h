/**
 * @file TDepSmallStrainContinuumModel.h
 * @brief Small strain continuum finite element model with a prescribed
 *        nodal temperature field.
 *
 * A copy of SmallStrainContinuumModel (fem/research) that also passes a
 * temperature to the material at every integration point. The
 * temperature is read from NodeTables of the data file, one table per
 * time, like nodal body-force temperatures (`BF,node,TEMP`) applied per
 * load step in ANSYS.
 *
 * Input:
 *
 * @code
 *   model.solid =
 *   {
 *     type           = "TDepSmallStrainContinuum";
 *     elements       = "DomainElems";
 *     shape          = { type = "Quad4"; intScheme = "Gauss2*Gauss2"; };
 *
 *     tempTableTimes = [ 0.0, 1.0 ];           // TEMP_TABLE_TIMES
 *     tempTables     = [ "temp0", "temp1" ];   // TEMP_TABLE_PROP
 *
 *     material       = { type = "TDepHooke"; ... };
 *   };
 * @endcode
 *
 * with, in the data file, one NodeTable per name:
 *
 * @code
 *   <NodeTable name = "temp0">
 *     <Section columns = "temp">
 *       all 20.0;
 *     </Section>
 *   </NodeTable>
 * @endcode
 *
 * Rules:
 *  - Each table has exactly one column, and a value for every node of
 *    the elements of this model.
 *  - `tempTableTimes` is strictly increasing and has one time per table.
 *    It may be left out when there is a single table.
 *  - At time t the nodal temperature is interpolated linearly between
 *    the two tables whose times bracket t; before the first time and
 *    after the last one it is that of the first or the last table.
 *  - The temperature at an integration point is interpolated from the
 *    element nodes with the shape functions.
 *  - Without tables the temperature is the reference temperature `tref`
 *    of the material (a TDepMaterial), or 0 for other materials, so
 *    there is no thermal strain (as ANSYS `TUNIF` defaults to `TREF`).
 *
 * The material gets the temperatures at the old and the current time
 * (`temp0`, `temp`). For a TDepMaterial the mass matrix uses rho(T) at
 * the current time.
 *
 * @par Changelog
 * - **08 December 2026 (RB):** Copied from SmallStrainContinuumModel;
 *   added the nodal temperature tables.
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
 *     - [19 December 2026] weak form equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef TDEP_SMALL_STRAIN_CONTINUUM_MODEL_H
#define TDEP_SMALL_STRAIN_CONTINUUM_MODEL_H

/* Include jem and jive headers */
#include <jem/base/Array.h>
#include <jem/base/System.h>
#include <jem/io/PrintWriter.h>
#include <jem/numeric/algebra/matmul.h>
#include <jem/numeric/algebra/MatmulChain.h>
#include <jem/numeric/sparse/utilities.h>
#include <jem/util/Properties.h>
#include <jive/util/utilities.h>
#include <jive/util/Table.h>
#include <jive/util/XTable.h>
#include <jive/util/XDofSpace.h>
#include <jive/util/Printer.h>
#include <jive/util/Assignable.h>
#include <jive/util/Constraints.h>
#include <jive/algebra/MatrixBuilder.h>
#include <jive/model/Model.h>
#include <jive/model/ModelFactory.h>
#include <jive/model/StateVector.h>
#include <jive/geom/InternalShape.h>
#include <jive/geom/IShapeFactory.h>
#include <jive/fem/ElementGroup.h>
#include <jive/util/Globdat.h>

/* Include eagle headers */
#include "util/ShapeUtils.h"
#include "materials/research/Material.h"
#include "materials/commercial/TDepMaterial.h"

using namespace jem;

using jem::numeric::matmul;
using jem::numeric::MatmulChain;
using jem::util::SparseArray;
using jem::util::Properties;
using jive::Vector;
using jive::IdxVector;
using jive::IntMatrix;
using jive::Matrix;
using jive::StringVector;
using jive::util::Table;
using jive::util::XTable;
using jive::util::XDofSpace;
using jive::util::Assignable;
using jive::util::Constraints;
using jive::algebra::MatrixBuilder;
using jive::model::Model;
using jive::geom::IShape;
using jive::fem::NodeSet;
using jive::fem::ElementSet;
using jive::fem::ElementGroup;
using jive::util::Globdat;

//=======================================================================
//   typedefs
//=======================================================================

/** @name Matrix chain and mesh aliases */
///@{
typedef MatmulChain<double, 1> MChain1;  ///< Matrix times vector
typedef MatmulChain<double, 2> MChain2;  ///< Product of two matrices
typedef MatmulChain<double, 3> MChain3;  ///< Product of three matrices
typedef MatmulChain<double, 4> MChain4;  ///< Product of four matrices

typedef ElementSet             ElemSet;    ///< Element set
typedef ElementGroup           ElemGroup;  ///< Element group
///@}

//=======================================================================
//   class TDepSmallStrainContinuumModel
//=======================================================================

/**
 * @brief Small strain continuum finite element model with a nodal
 *        temperature field read from NodeTables.
 *
 * Same element formulation as SmallStrainContinuumModel, including
 * the axisymmetric option (`state = "AXISYMMETRIC"` in the material).
 * See the file comment for the temperature input.
 *
 * @par Weak form
 * Find the displacement \f$\boldsymbol{u}\f$ such that, for all
 * admissible variations \f$\delta\boldsymbol{u}\f$ and for the given
 * temperature field \f$T(\boldsymbol{x}, t)\f$,
 * \f[
 *   \int_\Omega \rho(T) \, \delta\boldsymbol{u} \cdot \ddot{\boldsymbol{u}} \, d\Omega
 *   + \int_\Omega \delta\boldsymbol{\varepsilon} :
 *     \boldsymbol{\sigma}(\boldsymbol{\varepsilon}, T) \, d\Omega
 *   = \int_\Omega \delta\boldsymbol{u} \cdot \boldsymbol{b} \, d\Omega
 *   + \int_{\Gamma_t} \delta\boldsymbol{u} \cdot \bar{\boldsymbol{t}} \, d\Gamma ,
 *   \qquad
 *   \boldsymbol{\varepsilon} = \tfrac{1}{2} \left( \nabla\boldsymbol{u} + \nabla\boldsymbol{u}^T \right) .
 * \f]
 * The thermal strain is part of the material law (see TDepMaterial),
 * so it appears in the internal force and not as a separate load. The
 * loads come from the load models; the inertia term is used only by
 * solvers that ask for the mass matrix.
 *
 * @par Temperature
 * Between the table times \f$t_i\f$ and \f$t_{i+1}\f$ the temperature in
 * an integration point is
 * \f[
 *   T(\boldsymbol{x}, t) = \sum_a N_a(\boldsymbol{x}) \left[
 *     \frac{t_{i+1} - t}{t_{i+1} - t_i} \, T_a^{(i)}
 *     + \frac{t - t_i}{t_{i+1} - t_i} \, T_a^{(i+1)} \right] .
 * \f]
 *
 * @par Discrete form
 * \f[
 *   \mathbf{f}_{int} = \int_\Omega \mathbf{B}^T \boldsymbol{\sigma} \, d\Omega , \qquad
 *   \mathbf{K} = \int_\Omega \mathbf{B}^T
 *     \frac{\partial\boldsymbol{\sigma}}{\partial\boldsymbol{\varepsilon}} \mathbf{B} \, d\Omega , \qquad
 *   \mathbf{M} = \int_\Omega \rho(T) \, \mathbf{N}^T \mathbf{N} \, d\Omega .
 * \f]
 */
class TDepSmallStrainContinuumModel : public Model
{
 public:

  typedef TDepSmallStrainContinuumModel Self;   ///< This class
  typedef Model                         Super;  ///< Base class

  static const char* DOF_NAMES[3];         ///< Displacement degree-of-freedom names
  static const char* SHAPE_PROP;           ///< Property key for element shape
  static const char* MATERIAL_PROP;        ///< Property key for material model
  static const char* TEMP_TABLE_TIMES;     ///< "tempTableTimes": time of each temperature table (array of doubles)
  static const char* TEMP_TABLE_PROP;      ///< "tempTables": NodeTable names in the data file (array of strings)
  static const char* STRESS_NAMES[4][6];   ///< Voigt component names per rank

  /**
   * @brief Constructs a `TDepSmallStrainContinuumModel` instance.
   *
   * @param[in] name    Model instance name.
   * @param[in] conf    Configuration properties written by the model.
   * @param[in] props   User-supplied input properties.
   * @param[in] globdat Global simulation database.
   */
  TDepSmallStrainContinuumModel
  ( const String&     name,
    const Properties& conf,
    const Properties& props,
    const Properties& globdat );

  /**
   * @brief Configures the material and reads the temperature tables.
   *
   * @param[in] props   User-supplied input properties.
   * @param[in] globdat Global simulation database (holds the NodeTables).
   */
  virtual void configure
  ( const Properties& props,
    const Properties& globdat ) override;

  /**
   * @brief Populates configuration properties with active model settings.
   *
   * @param[out] conf    Configuration properties object.
   * @param[in]  globdat Global simulation database.
   */
  virtual void getConfig
  ( const Properties& conf,
    const Properties& globdat ) const override;

  /**
   * @brief Handles model actions dispatched by the solver or post-processors.
   *
   * @param[in]     action  Action identifier string.
   * @param[in,out] params  Action-specific parameter properties.
   * @param[in]     globdat Global simulation database.
   *
   * @return `true` if the action was recognized and handled, `false` otherwise.
   */
  virtual bool takeAction
  ( const String&     action,
    const Properties& params,
    const Properties& globdat ) override;

 protected:

  /**
   * @brief Protected destructor; managed via reference counting.
   */
  virtual ~TDepSmallStrainContinuumModel();

 private:

  /**
   * @brief Assembles the tangent stiffness matrix and internal force vector.
   *
   * @param[out] mbuilder Matrix builder for the stiffness matrix.
   * @param[out] force    Internal force vector.
   * @param[in]  state0   State vector from the previous time/load step.
   * @param[in]  state    Current state vector.
   * @param[in]  time0    Time at the previous step.
   * @param[in]  time     Time at the current step.
   */
  void getMatrix_
  ( Ref<MatrixBuilder> mbuilder,
    const Vector&      force,
    const Vector&      state0,
    const Vector&      state,
    const double&      time0,
    const double&      time );

  /**
   * @brief Assembles the mass matrix (rho(T) at `time` for a
   *        TDepMaterial).
   *
   * @param[out] mbuilder Matrix builder for the mass matrix.
   * @param[in]  time     Current time.
   */
  void getMatrix2_
  ( MatrixBuilder& mbuilder,
    const double   time );

  /**
   * @brief Populates post-processing tables requested via `params`.
   *
   * Supported tables: `stress` and `strain`, on either nodes
   * (smoothed) or elements (integration-point average).
   */
  bool getTable_
  ( const Properties& params,
    const Properties& globdat );

  /**
   * @brief Computes nodal stresses (shape-function weighted average).
   */
  void getStress_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /**
   * @brief Computes element-averaged stresses (mean over integration points).
   */
  void getElemStress_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /**
   * @brief Computes nodal strains (shape-function weighted average).
   */
  void getStrain_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /**
   * @brief Computes element-averaged strains (mean over integration points).
   */
  void getElemStrain_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /**
   * @brief Shared implementation of the stress and strain tables.
   *
   * @param[out] table      Output table (node or element rows).
   * @param[in]  weights    Row weights; the weights of the rows written
   *                        are incremented.
   * @param[in]  wantStress `true` for stress, `false` for strain.
   * @param[in]  nodal      `true` for node rows, `false` for element rows.
   * @param[in]  globdat    Global simulation database.
   */
  void getPostData_
  ( XTable&           table,
    const Vector&     weights,
    const bool        wantStress,
    const bool        nodal,
    const Properties& globdat );

  /**
   * @brief Writes internal material variables to a table (no-op for linear elastic models).
   *
   * @param[out] table   Output table for internal variables.
   * @param[in]  weights Weighting vector for table assembly.
   */
  void getIntVars_
  ( XTable&       table,
    const Vector& weights );

  /**
   * @brief Checks or commits step state (no-op for linear elastic models).
   *
   * @param[in,out] params Step commit parameters.
   */
  void checkCommit_
  ( const Properties& params );

  /**
   * @brief Initializes the mapping between integration points and material points.
   */
  void initializeIPMPMap_();

  /**
   * @brief Read `tempTableTimes` and `tempTables`, and copy the
   *        NodeTables into nodeTemps_.
   */
  void readTempTables_
  ( const Properties& myProps,
    const Properties& globdat );

  /**
   * @brief Nodal temperatures of one element at time t.
   *
   * @param[out] temps  Temperature of each node of `inodes`.
   * @param[in]  inodes Node indices.
   * @param[in]  t      Time.
   */
  void getNodeTemps_
  ( Vector&          temps,
    const IdxVector& inodes,
    const double     t ) const;

 private:

  Assignable<ElemGroup>    egroup_;        ///< Element group assigned to this model
  Assignable<ElemSet>      elems_;         ///< Element set corresponding to `egroup_`
  Assignable<NodeSet>      nodes_;         ///< Unique node set corresponding to `elems_`

  int                      rank_;          ///< Spatial dimension / mesh rank
  bool                     axisym_;        ///< Axisymmetric (material state AXISYMMETRIC, 2D)

  Ref<IShape>              shape_;         ///< Interpolation shape function
  Ref<XDofSpace>           dofs_;          ///< Degree-of-freedom space
  IdxVector                dofTypes_;      ///< Indices of registered DoF types

  Ref<Material>            material_;      ///< Small strain material evaluated at integration points
  Ref<TDepMaterial>        tdepMat_;       ///< `material_` if it is a TDepMaterial, else null

  ShapeGradsFunc           getShapeGrads_; ///< Rank-dependent shape-gradient (B-matrix) helper
  ShapeFunc                getShapeFuncs_; ///< Rank-dependent shape-function (N-matrix) helper

  SparseArray<int, 2>      ipMpMap_;       ///< Mapping from integration points to material points

  // Temperature field

  Vector                   tableTimes_;    ///< Time of each temperature table
  StringVector             tableNames_;    ///< NodeTable names
  Matrix                   nodeTemps_;     ///< Nodal temperatures, (node index, table)
  double                   defaultTemp_;   ///< Temperature without tables (tref or 0)
};

#endif
