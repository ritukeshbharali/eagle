/** @file PhaseFractureModel.h
 *  @brief Phase-field fracture model.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 14 June 2022
 *
 *  Updates (when, what and who)
 *     - [06 August 2022] replaced hard-coded Amor phase
 *       field model with generic material update to
 *       different phase-field material models. (RB)
 *
 *     - [21 February 2023] added 'keepOffDiags' option
 *       in assembling the stiffness matrix. By default,
 *       it is set to 'false'. (RB)
 *
 *     - [22 February 2023] added getDissipation function
 *       for dissipation based arc-length solver. Set
 *       arcLenMode = true in the .pro input file to
 *       activate this option. (RB)
 *
 *     - [25 December 2023] removed getIntForce_,
 *       getMatrix_ returns the internal force if
 *       mbuilder = nullptr. Eliminates duplicate code. (RB)
 *
 *     - [05 December 2026] Adapted to eagle: eagle Material /
 *       PhaseFractureMaterial interface and the SmallStrainContinuumModel
 *       layout (getStress_, getElemStress_, ..., getPostData_). Large
 *       strain (total Lagrangian) kinematics for LARGE_STRAIN materials,
 *       axisymmetry, COMMIT copies and CANCEL restores the history.
 *       Lower bound penalty on phi (the unused 'beta_' penalty of the
 *       falcon version).
 *       Removed the arc-length function (no arc-length solver in eagle),
 *       the unused element removal code and the TbFiller output. (RB)
 *
 *     - [12 December 2026] Arc-length function restored for
 *       FlexArclenModule (`arcLenMode`, ArclenActions::GET_ARC_FUNC),
 *       with the eagle kinematics (small/large strain, axisymmetric). (RB)
 */

#ifndef PHASE_FRACTURE_MODEL_H
#define PHASE_FRACTURE_MODEL_H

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
#include "materials/research/phasefield/PhaseFractureMaterial.h"

using namespace jem;

using jem::numeric::matmul;
using jem::numeric::MatmulChain;
using jem::util::SparseArray;
using jem::util::Properties;
using jive::Vector;
using jive::IdxVector;
using jive::Matrix;
using jive::util::XTable;
using jive::util::XDofSpace;
using jive::util::Assignable;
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

/** @name Mesh aliases */
///@{
typedef ElementSet             ElemSet;
typedef ElementGroup           ElemGroup;
///@}

//=======================================================================
//   class PhaseFractureModel
//=======================================================================

/** @brief
 *  The PhaseFractureModel class implements a monolithic phase-field
 *  fracture model.
 *
 *  The unknowns are the displacements (`ux`, `uy`, `uz`) and the phase
 *  field (`phi`; 0 intact, 1 broken). The energy functional is
 *
 *    int g(phi) Psi+(eps) + Psi-(eps)
 *        + Gc/cw ( w(phi)/l0 + l0 |grad phi|^2 ) dV,
 *
 *  with the split of the elastic energy given by the material (see
 *  PhaseFractureMaterial). Irreversibility is enforced with the history
 *  field H = max Psi+ over the load history, which replaces Psi+ in the
 *  phase-field equation.
 *
 *  `fractureType` selects w(phi) and the degradation function
 *  g(phi) = (1-phi)^p / ((1-phi)^p + a1 phi (1 + a2 phi + a2 a3 phi^2)):
 *
 *  | fractureType     | w(phi)        | g(phi)                       | needs           |
 *  |------------------|---------------|------------------------------|-----------------|
 *  | `at1`            | phi           | (1-phi)^2                    |                 |
 *  | `at2`            | phi^2         | (1-phi)^2                    |                 |
 *  | `czmLinear`      | 2 phi - phi^2 | rational, p = 2              | tensileStrength |
 *  | `czmExponential` | 2 phi - phi^2 | rational, p = 2.5            | tensileStrength |
 *  | `czmCornelissen` | 2 phi - phi^2 | rational, p = 2              | tensileStrength |
 *  | `czmHyperbolic`  | 2 phi - phi^2 | rational, p = 4              | tensileStrength |
 *
 *  For `at1` and the cohesive models the history starts at the elastic
 *  threshold Psi0 (3 Gc / 16 l0, resp. ft^2 / 2E), so that the phase
 *  field stays zero below it.
 *
 *  These models (w'(0) > 0) also need phi >= 0, which is not enforced by
 *  the equations: next to a crack phi becomes negative, and with the
 *  cohesive degradation functions g(phi < 0) > 1. The lower bound is
 *  imposed with the penalty term gamma/2 \<phi\>-^2 of Gerasimov and De
 *  Lorenzis (2019, DOI: 10.1016/j.cma.2019.05.038). The default
 *
 *    gamma = 8/3 Gc w'(0) / (cw l0) * 27 / (64 TOL^2),  TOL = 0.01,
 *
 *  is their value for `at1` (Gc/l0 27/(64 TOL^2)) and keeps phi above
 *  about -TOL; it is scaled by the slope of the crack density for the
 *  cohesive models and is zero for `at2`. `penalty = 0` switches it off.
 *
 *  The kinematics follow the material: a SMALL_STRAIN material gives a
 *  small strain model (as SmallStrainContinuum), a LARGE_STRAIN material
 *  (NeoHookePhase, MooneyRivlinPhase) a total Lagrangian model (as
 *  TotalLagrangianContinuum). In 2D, `state = "AXISYMMETRIC"` in the
 *  material selects the axisymmetric formulation (x = z, y = r).
 *
 *  Properties:
 *
 *  | property            | meaning                                      | default |
 *  |---------------------|----------------------------------------------|---------|
 *  | `shape`             | element shape                                |         |
 *  | `material`          | a phase-field material                       |         |
 *  | `fractureType`      | see above                                    |         |
 *  | `griffithEnergy`    | fracture energy Gc                           |         |
 *  | `lengthScale`       | regularisation length l0                     |         |
 *  | `tensileStrength`   | ft (cohesive models only)                    |         |
 *  | `residualStiffness` | k, added to g(phi)                           | 1e-7    |
 *  | `penalty`           | gamma of the lower bound penalty (see below) | auto    |
 *  | `keepOffDiags`      | assemble the u-phi coupling blocks           | false   |
 *  | `arcLenMode`        | answer ArclenActions::GET_ARC_FUNC (below)   | false   |
 *
 *  Without the coupling blocks (default, as in falcon) the matrix is
 *  symmetric and the iterations are a block approximation; this is
 *  meant for the BFGS solver, or for a stepper that reduces the step
 *  when Newton fails (AdaptiveStepping). With them
 *  (`keepOffDiags = true`) the matrix is the consistent tangent and
 *  Newton's method converges quadratically; the matrix is not
 *  symmetric, so declare it with `matrix.symmetric = false`.
 *
 *  With `arcLenMode = true` the model supplies the energy dissipated in
 *  the current step for the dissipation based arc-length method
 *  (FlexArclenModule with a DispArclenModel):
 *
 *    Delta = int ( g(phi_0) - g(phi) ) Psi+(u)
 *
 *  with phi_0 the phase field of the last converged step. In
 *  ArclenActions::GET_ARC_FUNC it stores Delta in globdat as
 *  XProps::FE_DISSIPATION (read by DispArclenModel, which must come
 *  after this model) and sets the Jacobian dDelta/d(u, phi):
 *
 *    dDelta/du   = int ( g(phi_0) - g(phi) ) B^T sigma+
 *    dDelta/dphi = - int g'(phi) Psi+ N
 *
 *  For large strain, sigma+ is the 2nd Piola-Kirchhoff stress and B is
 *  B_L(F).
 */

class PhaseFractureModel : public Model
{
 public:

  typedef PhaseFractureModel Self;
  typedef Model              Super;

  static const char* DOF_NAMES[3];          ///< Displacement DOF names
  static const char* PHI_NAME;              ///< Phase-field DOF name
  static const char* SHAPE_PROP;            ///< Property key for element shape
  static const char* MATERIAL_PROP;         ///< Property key for material model
  static const char* FRACTURE_TYPE_PROP;    ///< "fractureType"
  static const char* GRIFFITH_ENERGY_PROP;  ///< "griffithEnergy"
  static const char* LENGTH_SCALE_PROP;     ///< "lengthScale"
  static const char* TENSILE_STRENGTH_PROP; ///< "tensileStrength"
  static const char* RESIDUAL_STIFF_PROP;   ///< "residualStiffness"
  static const char* PENALTY_PROP;          ///< "penalty"
  static const char* KEEP_OFF_DIAGS_PROP;   ///< "keepOffDiags"
  static const char* ARCLEN_MODE_PROP;      ///< "arcLenMode"
  static const char* STRESS_NAMES[4][6];    ///< Voigt component names per rank

  /// Phase-field fracture model
  enum FractureType
  {
    AT1,
    AT2,
    CZM_LINEAR,
    CZM_EXPONENTIAL,
    CZM_CORNELISSEN,
    CZM_HYPERBOLIC
  };

  /**
   * @brief Constructs a `PhaseFractureModel` instance.
   *
   * @param[in] name    Model instance name.
   * @param[in] conf    Configuration properties written by the model.
   * @param[in] props   User-supplied input properties.
   * @param[in] globdat Global simulation database.
   */
  PhaseFractureModel
  ( const String&     name,
    const Properties& conf,
    const Properties& props,
    const Properties& globdat );

  /**
   * @brief Configures the material and the fracture parameters.
   */
  virtual void configure
  ( const Properties& props,
    const Properties& globdat ) override;

  /**
   * @brief Populates configuration properties with active model settings.
   */
  virtual void getConfig
  ( const Properties& conf,
    const Properties& globdat ) const override;

  /**
   * @brief Handles model actions dispatched by the solver or post-processors.
   *
   * @return `true` if the action was recognized and handled, `false` otherwise.
   */
  virtual bool takeAction
  ( const String&     action,
    const Properties& params,
    const Properties& globdat ) override;

  /**
   * @brief Degradation function and its derivatives.
   *
   * @param[out] g    g(phi) (including the residual stiffness)
   * @param[out] dg   g'(phi)
   * @param[out] ddg  g''(phi)
   * @param[in]  phi  Phase field
   */
  void getDegradation
  ( double&           g,
    double&           dg,
    double&           ddg,
    const double      phi ) const;

 protected:

  /**
   * @brief Protected destructor; managed via reference counting.
   */
  virtual ~PhaseFractureModel();

 private:

  /**
   * @brief Assembles the tangent matrix and the internal force vector.
   *
   * @param[out] mbuilder Matrix builder; `nullptr` for the internal
   *                      force vector only.
   * @param[out] force    Internal force vector.
   * @param[in]  state    Current state vector.
   */
  void getMatrix_
  ( Ref<MatrixBuilder> mbuilder,
    const Vector&      force,
    const Vector&      state );

  /**
   * @brief Assembles the (consistent) mass matrix of the displacements.
   */
  void getMatrix2_
  ( MatrixBuilder& mbuilder );

  /**
   * @brief Dissipated energy of the step and its Jacobian, for the
   *        arc-length solver (ArclenActions::GET_ARC_FUNC).
   *
   * Sets XProps::FE_DISSIPATION in @p globdat, fills
   * ArclenParams::JACOBIAN10 and sets ArclenParams::JACOBIAN11 to 0.
   */
  void getArcFunc_
  ( const Properties& params,
    const Properties& globdat );

  /**
   * @brief Strain and B-matrix in one integration point.
   *
   * Small strain: strain = B u. Large strain: Green-Lagrange strain and
   * B_L(F), with F the deformation gradient (output).
   *
   * @param[out] strain  Strain (Voigt)
   * @param[out] bd      B-matrix (dstrain = bd du)
   * @param[out] defGrad Deformation gradient (large strain only)
   * @param[in]  disp    Element displacements
   * @param[in]  grad    Shape function gradients
   * @param[in]  sfunc   Shape functions (axisymmetric only)
   * @param[in]  radius  Radius (axisymmetric only)
   *
   * @return The hoop stretch F_tt (1 unless axisymmetric large strain).
   */
  double getStrain_
  ( Vector&           strain,
    Matrix&           bd,
    Matrix&           defGrad,
    const Vector&     disp,
    const Matrix&     grad,
    const Vector&     sfunc,
    const double      radius ) const;

  /**
   * @brief Populates post-processing tables requested via `params`.
   *
   * Supported tables: `stress`, `strain` and `history`, on either
   * nodes (smoothed) or elements (integration-point average).
   */
  bool getTable_
  ( const Properties& params,
    const Properties& globdat );

  /// Data written by getPostData_
  enum PostData
  {
    STRESS,   ///< Cauchy stress
    STRAIN,   ///< small strain or Green-Lagrange strain
    HISTORY   ///< history field H
  };

  /// @brief Add the stress, averaged to nodes, to @p table
  ///        (see getPostData_()).
  void getStress_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /// @brief Add the stress, averaged to elements, to @p table
  ///        (see getPostData_()).
  void getElemStress_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /// @brief Add the strain, averaged to nodes, to @p table
  ///        (see getPostData_()).
  void getStrain_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /// @brief Add the strain, averaged to elements, to @p table
  ///        (see getPostData_()).
  void getElemStrain_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /// @brief Add the history field H, averaged to nodes, to @p table
  ///        (see getPostData_()).
  void getHistory_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /// @brief Add the history field H, averaged to elements, to @p table
  ///        (see getPostData_()).
  void getElemHistory_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /**
   * @brief Shared implementation of the six table functions above.
   *
   * Values are added to `table` and the corresponding row weights
   * are added to `weights`; the caller divides by the weights.
   * The history is not changed.
   */
  void getPostData_
  ( XTable&           table,
    const Vector&     weights,
    const PostData    what,
    const bool        nodal,
    const Properties& globdat );

  /**
   * @brief Initializes the mapping between integration points and material points.
   */
  void initializeIPMPMap_();

  /**
   * @brief Input name of a fracture model type (for getConfig()).
   */
  static const char* fractureName_
  ( const FractureType type );

 private:

  Assignable<ElemGroup>      egroup_;        ///< Element group assigned to this model
  Assignable<ElemSet>        elems_;         ///< Element set corresponding to `egroup_`
  Assignable<NodeSet>        nodes_;         ///< Unique node set corresponding to `elems_`

  int                        rank_;          ///< Spatial dimension / mesh rank

  Ref<IShape>                shape_;         ///< Interpolation shape function
  Ref<XDofSpace>             dofs_;          ///< Degree-of-freedom space
  IdxVector                  dofTypes_;      ///< Displacement types, then phi
  IdxVector                  dispTypes_;     ///< Displacement DOF types (view of dofTypes_)
  IdxVector                  phiTypes_;      ///< Phase-field DOF type (view of dofTypes_)

  Ref<PhaseFractureMaterial> material_;      ///< Phase-field material

  bool                       largeStrain_;   ///< Total Lagrangian kinematics
  bool                       axisym_;        ///< Axisymmetric formulation

  ShapeGradsFunc             getShapeGrads_; ///< Small strain B-matrix helper
  BMatrixLinFunc             getBMatrixLin_; ///< Large strain B_L(F) helper
  ShapeFunc                  getShapeFuncs_; ///< N-matrix helper

  SparseArray<int, 2>        ipMpMap_;       ///< Integration point -> material point

  bool                       keepOffDiags_;  ///< Assemble the coupling blocks (default false)
  bool                       arcLenMode_;    ///< Answer GET_ARC_FUNC (default false)

  // Fracture parameters

  FractureType               fracType_;      ///< Fracture model
  double                     gc_;            ///< Griffith fracture energy
  double                     l0_;            ///< Length scale
  double                     sigmaT_;        ///< Tensile strength (cohesive)
  double                     resStiff_;      ///< Residual stiffness k
  double                     penalty_;       ///< Lower bound penalty gamma

  // Derived constants: w(phi) = eta phi + (1-eta) phi^2, cw, and the
  // degradation parameters p, a1, a2, a3; Psi0 is the initial history

  double                     cw_;    ///< Normalization constant cw of w(phi)
  double                     eta_;   ///< Linear part of w(phi): 1 (AT1), 0 (AT2), 2 (cohesive)
  double                     p_;     ///< Exponent p of the degradation g(phi)
  double                     a1_;    ///< Degradation parameter a1
  double                     a2_;    ///< Degradation parameter a2
  double                     a3_;    ///< Degradation parameter a3
  double                     psi0_;  ///< Initial history (threshold) Psi0

  Vector                     hist0_;         ///< History H, last converged step
  Vector                     hist_;          ///< History H, current iteration
};

#endif
