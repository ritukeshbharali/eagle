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
 *     - [19 December 2026] weak form equations in the docstring
 *       (MathJax). (RB)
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
typedef ElementSet             ElemSet;    ///< Element set
typedef ElementGroup           ElemGroup;  ///< Element group
///@}

//=======================================================================
//   class PhaseFractureModel
//=======================================================================

/** @brief
 *  The PhaseFractureModel class implements a monolithic phase-field
 *  fracture model.
 *
 *  The unknowns are the displacements (`ux`, `uy`, `uz`) and the phase
 *  field \f$\phi\f$ (`phi`; 0 intact, 1 broken). The energy functional
 *  is
 *  \f[
 *    \mathcal{E}(\boldsymbol{u}, \phi) = \int_\Omega \left[
 *      g(\phi) \, \Psi^+(\boldsymbol{\varepsilon}) + \Psi^-(\boldsymbol{\varepsilon})
 *      + \frac{G_c}{c_w} \left( \frac{w(\phi)}{l_0} + l_0 \, \vert\nabla\phi\vert^2 \right)
 *    \right] d\Omega ,
 *  \f]
 *  with the split of the elastic energy given by the material (see
 *  PhaseFractureMaterial).
 *
 *  @par Weak form
 *  Find \f$(\boldsymbol{u}, \phi)\f$ such that, for all admissible
 *  variations \f$(\delta\boldsymbol{u}, \delta\phi)\f$,
 *  \f[
 *    \int_\Omega \delta\boldsymbol{\varepsilon} :
 *      \left( g(\phi) \, \boldsymbol{\sigma}^+ + \boldsymbol{\sigma}^- \right) d\Omega
 *    = \int_\Omega \delta\boldsymbol{u} \cdot \boldsymbol{b} \, d\Omega
 *    + \int_{\Gamma_t} \delta\boldsymbol{u} \cdot \bar{\boldsymbol{t}} \, d\Gamma ,
 *  \f]
 *  \f[
 *    \int_\Omega \delta\phi \left( g'(\phi) \, \mathcal{H}
 *      + \frac{G_c}{c_w l_0} \, w'(\phi)
 *      + \gamma \, \langle\phi\rangle_- \right) d\Omega
 *    + \int_\Omega \frac{2 G_c l_0}{c_w} \, \nabla\delta\phi \cdot \nabla\phi \, d\Omega
 *    = 0 ,
 *  \f]
 *  with \f$\boldsymbol{\sigma}^\pm = \partial\Psi^\pm / \partial\boldsymbol{\varepsilon}\f$
 *  and \f$\langle\phi\rangle_- = \min(\phi, 0)\f$. Irreversibility is
 *  enforced with the history field
 *  \f[
 *    \mathcal{H}(t) = \max \left( \Psi_0 , \, \max_{\tau \le t}
 *      \Psi^+(\boldsymbol{\varepsilon}(\tau)) \right) ,
 *  \f]
 *  which replaces \f$\Psi^+\f$ in the phase-field equation. For a
 *  LARGE_STRAIN material \f$\boldsymbol{\varepsilon}\f$ and
 *  \f$\boldsymbol{\sigma}\f$ are replaced by the Green-Lagrange strain
 *  \f$\boldsymbol{E}\f$ and the 2nd Piola-Kirchhoff stress
 *  \f$\boldsymbol{S}\f$, and the integrals and gradients refer to the
 *  reference configuration. The loads come from the load models. For
 *  solvers that ask for the mass matrix, the inertia term
 *  \f$\int_\Omega \rho \, \delta\boldsymbol{u} \cdot \ddot{\boldsymbol{u}} \, d\Omega\f$
 *  is added to the first equation.
 *
 *  @par Discrete form
 *  With \f$\mathbf{N}, \mathbf{B}\f$ the shape functions and gradients of
 *  \f$\phi\f$ and \f$\mathbf{D}\f$ the degraded material tangent:
 *  \f[
 *    \mathbf{K}_{uu} = \int_\Omega \mathbf{B}_u^T \mathbf{D} \mathbf{B}_u \, d\Omega
 *      \; (+ \, \mathbf{K}_{geo}) , \qquad
 *    \mathbf{K}_{u\phi} = \int_\Omega g' \, \mathbf{B}_u^T \boldsymbol{\sigma}^+ \mathbf{N} \, d\Omega ,
 *  \f]
 *  \f[
 *    \mathbf{K}_{\phi\phi} = \int_\Omega \left[ \left( g'' \mathcal{H}
 *      + \frac{G_c}{c_w l_0} w'' + \gamma H(-\phi) \right) \mathbf{N}^T \mathbf{N}
 *      + \frac{2 G_c l_0}{c_w} \mathbf{B}^T \mathbf{B} \right] d\Omega .
 *  \f]
 *  \f$H\f$ is the Heaviside function and \f$\mathbf{K}_{geo}\f$ the
 *  geometric stiffness of TotalLagrangianContinuumModel (large strain
 *  only). \f$\mathbf{K}_{\phi u} = \mathbf{K}_{u\phi}^T\f$ in points where
 *  \f$\mathcal{H}\f$ grows, and zero elsewhere. The coupling blocks are
 *  assembled only with `keepOffDiags = true`.
 *
 *  @par Crack density and degradation functions
 *  `fractureType` selects \f$w(\phi)\f$, \f$c_w\f$ and the parameters of
 *  the degradation function (\f$k\f$ is the `residualStiffness`)
 *  \f[
 *    g(\phi) = \frac{(1 - \phi)^p}{(1 - \phi)^p
 *      + a_1 \phi \left( 1 + a_2 \phi + a_2 a_3 \phi^2 \right)} + k .
 *  \f]
 *
 *  | fractureType     | \f$w(\phi)\f$         | \f$c_w\f$ | \f$p\f$ | \f$a_1\f$ | \f$a_2\f$ | \f$a_3\f$ |
 *  |------------------|-----------------------|-----------|---------|-----------|-----------|-----------|
 *  | `at1`            | \f$\phi\f$            | 8/3       | 2       | 2         | -1/2      | 0         |
 *  | `at2`            | \f$\phi^2\f$          | 2         | 2       | 2         | -1/2      | 0         |
 *  | `czmLinear`      | \f$2\phi - \phi^2\f$  | \f$\pi\f$ | 2       | see below | -1/2      | 0         |
 *  | `czmExponential` | \f$2\phi - \phi^2\f$  | \f$\pi\f$ | 2.5     | see below | \f$2^{5/3} - 3\f$ | 0 |
 *  | `czmCornelissen` | \f$2\phi - \phi^2\f$  | \f$\pi\f$ | 2       | see below | 1.3868    | 0.6567    |
 *  | `czmHyperbolic`  | \f$2\phi - \phi^2\f$  | \f$\pi\f$ | 4       | see below | \f$2^{7/3} - 4.5\f$ | 0 |
 *
 *  For `at1` and `at2` this is \f$g(\phi) = (1 - \phi)^2 + k\f$. The
 *  cohesive models (`czm...`) need the `tensileStrength` \f$f_t\f$, with
 *  \f[
 *    a_1 = \frac{4 E G_c}{\pi l_0 f_t^2} .
 *  \f]
 *
 *  For `at1` and the cohesive models the history starts at the elastic
 *  threshold \f$\Psi_0\f$, so that the phase field stays zero below it:
 *  \f[
 *    \Psi_0 = \frac{3 G_c}{16 l_0} \;\; \text{(at1)} , \qquad
 *    \Psi_0 = 0 \;\; \text{(at2)} , \qquad
 *    \Psi_0 = \frac{f_t^2}{2 E} \;\; \text{(cohesive)} .
 *  \f]
 *
 *  @par Lower bound penalty
 *  The models with \f$w'(0) > 0\f$ also need \f$\phi \ge 0\f$, which is
 *  not enforced by the equations: next to a crack \f$\phi\f$ becomes
 *  negative, and with the cohesive degradation functions
 *  \f$g(\phi < 0) > 1\f$. The lower bound is imposed with the penalty term
 *  \f$\tfrac{\gamma}{2} \langle\phi\rangle_-^2\f$ of Gerasimov and De
 *  Lorenzis (2019, DOI: 10.1016/j.cma.2019.05.038). The default
 *  \f[
 *    \gamma = \frac{8}{3} \, \frac{G_c \, w'(0)}{c_w l_0} \,
 *             \frac{27}{64 \, \mathrm{TOL}^2} , \qquad \mathrm{TOL} = 0.01 ,
 *  \f]
 *  is their value for `at1`, \f$\frac{G_c}{l_0} \frac{27}{64 \, \mathrm{TOL}^2}\f$,
 *  and keeps \f$\phi\f$ above about \f$-\mathrm{TOL}\f$; it is scaled by
 *  the slope of the crack density for the cohesive models and is zero
 *  for `at2`. `penalty = 0` switches it off.
 *
 *  @par Kinematics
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
 *  \f[
 *    \Delta = \int_\Omega \left( g(\phi_0) - g(\phi) \right)
 *             \Psi^+(\boldsymbol{u}) \, d\Omega ,
 *  \f]
 *  with \f$\phi_0\f$ the phase field of the last converged step. In
 *  ArclenActions::GET_ARC_FUNC it stores \f$\Delta\f$ in globdat as
 *  XProps::FE_DISSIPATION (read by DispArclenModel, which must come
 *  after this model) and sets the Jacobian
 *  \f[
 *    \frac{\partial\Delta}{\partial\mathbf{a}} = \int_\Omega
 *      \left( g(\phi_0) - g(\phi) \right) \mathbf{B}_u^T \boldsymbol{\sigma}^+ \, d\Omega , \qquad
 *    \frac{\partial\Delta}{\partial\boldsymbol{\phi}} = - \int_\Omega
 *      g'(\phi) \, \Psi^+ \, \mathbf{N}^T \, d\Omega .
 *  \f]
 *  For large strain, \f$\boldsymbol{\sigma}^+\f$ is the 2nd
 *  Piola-Kirchhoff stress and \f$\mathbf{B}_u\f$ is
 *  \f$\mathbf{B}_L(\boldsymbol{F})\f$.
 */

class PhaseFractureModel : public Model
{
 public:

  typedef PhaseFractureModel Self;   ///< This class
  typedef Model              Super;  ///< Base class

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
   * Stores the energy in @p globdat (see DissipationUtils.h), adds the
   * Jacobian to ArclenParams::JACOBIAN10, which the solver has set to
   * zero, and sets ArclenParams::JACOBIAN11 to 0.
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
