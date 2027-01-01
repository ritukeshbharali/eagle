/**
 * @file TDepUpdatedLagrangianContinuumModel.h
 * @brief Large strain continuum finite element model with a prescribed
 *        nodal temperature field: updated Lagrangian, Hencky strain and
 *        Cauchy stress.
 *
 * The strain and stress measures are the logarithmic (Hencky) strain and
 * the true (Cauchy) stress. The integrals are taken
 * over the current configuration x = X + u:
 *
 *   F     = ( I - du/dx )^-1 = R U      deformation gradient
 *   sigHat = sigHat(ln U, T)            from a SMALL_STRAIN material
 *   sigma = R sigHat R^T                Cauchy stress
 *
 *   f_int = sum_ip  w  B^T sigma
 *   K     = sum_ip  w  ( B^T c B + K_geo(sigma) )
 *
 * with B and w of the current configuration and c the consistent
 * tangent (see HenckyKinematics).
 *
 * Input:
 *
 * @code
 *   matrix.symmetric = false;                  // see the rules
 *
 *   bulk = "TDepUpdatedLagrangianContinuum"
 *   {
 *     elements       = "DomainElems";
 *     shape          = { type = "Hex8"; intScheme = "Gauss2*Gauss2*Gauss2"; };
 *
 *     tempTableTimes = [ 0.0, 1.0 ];           // TEMP_TABLE_TIMES
 *     tempTables     = [ "temp0", "temp1" ];   // TEMP_TABLE_PROP
 *
 *     material       = { type = "TDepHooke"; ... };
 *   };
 * @endcode
 *
 * Rules:
 *  - The material is a SMALL_STRAIN material (TDepHooke, BISO, MISO,
 *    BKIN, MKIN, Hooke, ...). It gets ln U in place of the small strain,
 *    so the additive split into elastic, plastic and thermal strain is
 *    one of logarithmic strains.
 *  - A thermal strain eps_th(T) is a logarithmic strain: the stress-free
 *    stretch is exp(eps_th), not 1 + eps_th.
 *  - The tangent is not symmetric: use `matrix.symmetric = false`.
 *  - 2D meshes: PLANE_STRAIN and AXISYMMETRIC. PLANE_STRESS is rejected.
 *  - The temperature tables are those of TDepSmallStrainContinuumModel:
 *    one NodeTable with one column per time, linear interpolation in
 *    time (constant outside the range) and with the shape functions in
 *    space. Without tables the temperature is `tref` of the material.
 *  - The mass is that of the reference configuration, with rho(tref), as
 *    in BodyLoad.
 *
 * Post-processing tables (on nodes or elements):
 *   - `stress`      : Cauchy stress sigma
 *   - `strain`      : Hencky strain ln V (engineering shear)
 *   - `temperature` : temperature (column `temp`)
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [30 December 2026] First version, from
 *       TDepSmallStrainContinuumModel. (RB)
 */

#ifndef TDEP_UPDATED_LAGRANGIAN_CONTINUUM_MODEL_H
#define TDEP_UPDATED_LAGRANGIAN_CONTINUUM_MODEL_H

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
#include "util/HenckyUtils.h"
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
//   class TDepUpdatedLagrangianContinuumModel
//=======================================================================

/**
 * @brief Updated Lagrangian continuum finite element model with a nodal
 *        temperature field read from NodeTables.
 *
 * See the file comment for the input.
 *
 * @par Weak form
 * In the current configuration \f$\Omega\f$, find the displacement
 * \f$\boldsymbol{u}\f$ such that, for all admissible variations
 * \f$\delta\boldsymbol{u}\f$ and for the given temperature field
 * \f$T(\boldsymbol{X}, t)\f$,
 * \f[
 *   \int_{\Omega_0} \rho_0 \, \delta\boldsymbol{u} \cdot \ddot{\boldsymbol{u}} \, d\Omega_0
 *   + \int_\Omega \nabla\delta\boldsymbol{u} : \boldsymbol{\sigma} \, d\Omega
 *   = \delta W_{ext} .
 * \f]
 * This model assembles the left-hand side. The loads come from the load
 * models, which act on the reference configuration.
 *
 * @par Constitutive law
 * With \f$\boldsymbol{F} = (\boldsymbol{I} - \partial\boldsymbol{u} / \partial\boldsymbol{x})^{-1}
 * = \boldsymbol{R} \boldsymbol{U}\f$, the small strain material
 * \f$\hat{\boldsymbol{\sigma}}(\boldsymbol{\varepsilon}, T)\f$ is used as
 * \f[
 *   \boldsymbol{\sigma} = \boldsymbol{R} \,
 *     \hat{\boldsymbol{\sigma}}(\ln\boldsymbol{U}, T) \, \boldsymbol{R}^T .
 * \f]
 * For an isotropic elastic material this is
 * \f$\boldsymbol{\sigma} = \hat{\boldsymbol{\sigma}}(\ln\boldsymbol{V}, T)\f$.
 * The history variables of a material stay in the frame of
 * \f$\boldsymbol{U}\f$, which does not rotate.
 *
 * @par Discrete form
 * \f[
 *   \mathbf{f}_{int} = \int_\Omega \mathbf{B}^T \boldsymbol{\sigma} \, d\Omega , \qquad
 *   \mathbf{K}^{ab} = \int_\Omega \mathbf{B}_a^T \mathbf{c} \, \mathbf{B}_b \, d\Omega
 *     + \boldsymbol{I} \int_\Omega \nabla N_a \cdot \boldsymbol{\sigma} \, \nabla N_b \, d\Omega ,
 * \f]
 * with the gradients \f$\nabla = \partial / \partial\boldsymbol{x}\f$ and
 * the tangent \f$\mathbf{c}\f$ of HenckyKinematics. As \f$\boldsymbol{\sigma}\f$, and not
 * \f$J \boldsymbol{\sigma}\f$, is a function of the Hencky strain,
 * \f$\mathbf{c}\f$ and \f$\mathbf{K}\f$ are not symmetric.
 *
 * @par Axisymmetry
 * Selected with `state = "AXISYMMETRIC"` in the material: x is the axial
 * coordinate and y the radius. The hoop stretch is \f$r / R\f$, B gets
 * the row \f$N_a / r\f$, the geometric stiffness the term
 * \f$\sigma_{\theta\theta} N_a N_b / r^2\f$, and the weights are
 * multiplied by \f$2 \pi r\f$, with \f$r\f$ the current radius.
 */
class TDepUpdatedLagrangianContinuumModel : public Model
{
 public:

  typedef TDepUpdatedLagrangianContinuumModel Self;   ///< This class
  typedef Model                         Super;  ///< Base class

  static const char* DOF_NAMES[3];         ///< Displacement degree-of-freedom names
  static const char* SHAPE_PROP;           ///< Property key for element shape
  static const char* MATERIAL_PROP;        ///< Property key for material model
  static const char* TEMP_TABLE_TIMES;     ///< "tempTableTimes": time of each temperature table (array of doubles)
  static const char* TEMP_TABLE_PROP;      ///< "tempTables": NodeTable names in the data file (array of strings)
  static const char* STRESS_NAMES[4][6];   ///< Voigt component names per rank

  /**
   * @brief Constructs a `TDepUpdatedLagrangianContinuumModel` instance.
   *
   * @param[in] name    Model instance name.
   * @param[in] conf    Configuration properties written by the model.
   * @param[in] props   User-supplied input properties.
   * @param[in] globdat Global simulation database.
   */
  TDepUpdatedLagrangianContinuumModel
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
  virtual ~TDepUpdatedLagrangianContinuumModel();

 private:

  /**
   * @brief Quantity written by getPostData_.
   */
  enum PostData
  {
    CAUCHY_STRESS,   ///< Cauchy stress sigma
    HENCKY_STRAIN,   ///< Hencky strain ln V
    TEMPERATURE      ///< Temperature
  };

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
   * @brief Assembles the mass matrix (reference volume and density).
   *
   * @param[out] mbuilder Matrix builder for the mass matrix.
   */
  void getMatrix2_
  ( MatrixBuilder& mbuilder );

  /**
   * @brief Shape function gradients and weights of one element in the
   *        current configuration.
   *
   * @param[out]    grads     Gradients dN/dx.
   * @param[out]    ipWeights Weights (times 2 pi r in axisymmetry).
   * @param[out]    radii     Current radii (axisymmetry only).
   * @param[in,out] coords    Reference coordinates; current ones on return.
   * @param[in]     disp      Element displacements.
   * @param[in]     sfuncs    Shape functions.
   */
  void getCurrentShape_
  ( const Cubix&   grads,
    Vector&        ipWeights,
    Vector&        radii,
    const Matrix&  coords,
    const Vector&  disp,
    const Matrix&  sfuncs ) const;

  /**
   * @brief Kinematics of one integration point, for the old and the
   *        current displacements.
   *
   * @param[out] kin0   Kinematics of the old step.
   * @param[out] kin    Current kinematics.
   * @param[in]  disp0  Old element displacements.
   * @param[in]  disp   Current element displacements.
   * @param[in]  grad   Gradients dN/dx in the current configuration.
   * @param[in]  sfunc  Shape functions.
   * @param[in]  radius Current radius (axisymmetry only).
   *
   * @throws jem::Exception if the element is turned inside out; a
   *         stepper then reduces the step.
   */
  void getKinematics_
  ( HenckyKinematics&  kin0,
    HenckyKinematics&  kin,
    const Vector&      disp0,
    const Vector&      disp,
    const Matrix&      grad,
    const Vector&      sfunc,
    const double       radius ) const;

  /**
   * @brief Populates post-processing tables requested via `params`.
   *
   * Supported tables: `stress`, `strain` and `temperature`, on either nodes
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
   * @brief Shared implementation of the tables.
   *
   * @param[out] table      Output table (node or element rows).
   * @param[in]  weights    Row weights; the weights of the rows written
   *                        are incremented.
   * @param[in]  what       Quantity to compute.
   * @param[in]  nodal      `true` for node rows, `false` for element rows.
   * @param[in]  globdat    Global simulation database.
   */
  void getPostData_
  ( XTable&           table,
    const Vector&     weights,
    const PostData    what,
    const bool        nodal,
    const Properties& globdat );

  /**
   * @brief Writes internal material variables to a table (no-op).
   *
   * @param[out] table   Output table for internal variables.
   * @param[in]  weights Weighting vector for table assembly.
   */
  void getIntVars_
  ( XTable&       table,
    const Vector& weights );

  /**
   * @brief Checks or commits step state (no-op).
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

  Ref<Material>            material_;      ///< Small strain material; gets the Hencky strain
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
