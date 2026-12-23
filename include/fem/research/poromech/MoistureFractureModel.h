/** @file MoistureFractureModel.h
 *  @brief Moisture diffusion, hygral shrinkage / swelling and phase-field
 *         fracture (desiccation cracking), small or large strain.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 21 December 2026
 *
 *  Updates (when, what and who)
 *     - [21 December 2026] First version, after Lan et al. (2024),
 *       Computers and Geotechnics 171, 106373. The layout follows
 *       PhaseFractureModel: the same fracture types, degradation
 *       functions, lower bound penalty and post-processing functions,
 *       and the kinematics follow the material (SMALL_STRAIN: small
 *       strain, LARGE_STRAIN: total Lagrangian with a multiplicative
 *       hygral split), also axisymmetric. (RB)
 *     - [21 December 2026] Parallel runs: the sampled node is found
 *       over all processes and reported once. (RB)
 */

#ifndef MOISTURE_FRACTURE_MODEL_H
#define MOISTURE_FRACTURE_MODEL_H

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
//   class MoistureFractureModel
//=======================================================================

/** @brief
 *  The MoistureFractureModel class implements a monolithic model of
 *  moisture diffusion, hygral shrinkage (or swelling) and phase-field
 *  fracture, for desiccation cracking of soils (Lan et al. 2024, DOI:
 *  10.1016/j.compgeo.2024.106373).
 *
 *  The unknowns are the displacements (`ux`, `uy`, `uz`), the moisture
 *  change \f$\Delta w = w - w_0\f$ (`dw`; \f$w\f$ is the gravimetric
 *  moisture content and \f$w_0\f$ its initial value, so that the state
 *  starts at zero) and the phase field \f$\phi\f$ (`phi`; 0 intact,
 *  1 broken).
 *
 *  @par Moisture and hygral strain
 *  The moisture follows Fick's law, uncoupled from the deformation and
 *  the cracks (eq. 4 of the paper):
 *  \f[
 *    \frac{\partial w}{\partial t} = D \, \nabla^2 w .
 *  \f]
 *  A change of moisture gives the isotropic hygral strain
 *  \f$\varepsilon_w \boldsymbol{I}\f$ with
 *  \f[
 *    \varepsilon_w(w) = \int_{w_0}^{w} \alpha(\xi) \, d\xi , \qquad
 *    \alpha(w) = \alpha_{max} \left\langle \frac{w - w_{rs}}{w_n - w_{rs}}
 *      \right\rangle_{[0,1]} ,
 *  \f]
 *  i.e. no shrinkage below the residual moisture \f$w_{rs}\f$, a linear
 *  ramp of the shrinkage coefficient up to \f$\alpha_{max}\f$ at
 *  \f$w_n\f$, and \f$\alpha_{max}\f$ above (Fig. 7c of the paper). The
 *  hygral strain also acts out of plane in plane strain (the zz
 *  component).
 *
 *  @par Kinematics
 *  As in PhaseFractureModel the kinematics follow the material:
 *   - SMALL_STRAIN material: \f$\boldsymbol{\varepsilon}_e =
 *     \boldsymbol{\varepsilon} - \varepsilon_w \boldsymbol{I}\f$, and the
 *     material gives \f$\boldsymbol{\sigma}(\boldsymbol{\varepsilon}_e)\f$
 *     and \f$\Psi^+(\boldsymbol{\varepsilon}_e)\f$.
 *   - LARGE_STRAIN material (total Lagrangian): multiplicative split
 *     \f$\boldsymbol{F} = \boldsymbol{F}_e \boldsymbol{F}_w\f$ with
 *     \f$\boldsymbol{F}_w = \lambda \boldsymbol{I}\f$,
 *     \f$\lambda = 1 + \varepsilon_w\f$. With the elastic Green-Lagrange
 *     strain
 *     \f$\boldsymbol{E}_e = \boldsymbol{E} / \lambda^2
 *       + \tfrac12 (\lambda^{-2} - 1) \boldsymbol{I}\f$
 *     the material gives \f$\boldsymbol{S}_e\f$, \f$\mathbb{D}_e\f$ and
 *     \f$\Psi_e^+\f$ (per unit intermediate volume). The 2nd
 *     Piola-Kirchhoff stress, its tangent and the crack driving energy
 *     (per unit reference volume) are
 *     \f[
 *       \boldsymbol{S} = \lambda \boldsymbol{S}_e , \qquad
 *       \frac{\partial\boldsymbol{S}}{\partial\boldsymbol{E}} =
 *         \frac{1}{\lambda} \mathbb{D}_e , \qquad
 *       \Psi^+ = \lambda^3 \Psi_e^+ .
 *     \f]
 *     The moisture equation is solved in the reference configuration.
 *
 *  In 2D, `state = "AXISYMMETRIC"` in the material selects the
 *  axisymmetric formulation (x = z, y = r).
 *
 *  @par Weak form
 *  For all admissible variations
 *  \f$(\delta\boldsymbol{u}, \delta w, \delta\phi)\f$:
 *  \f[
 *    \int_\Omega \delta\boldsymbol{\varepsilon} : \boldsymbol{\sigma} \, d\Omega
 *    = \int_\Omega \delta\boldsymbol{u} \cdot \boldsymbol{b} \, d\Omega
 *    + \int_{\Gamma_t} \delta\boldsymbol{u} \cdot \bar{\boldsymbol{t}} \, d\Gamma ,
 *  \f]
 *  \f[
 *    \int_\Omega \delta w \, \frac{w - w_n}{D \, \Delta t} \, d\Omega
 *    + \int_\Omega \nabla\delta w \cdot \nabla w \, d\Omega
 *    = \int_{\Gamma_q} \delta w \, \bar{q} \, d\Gamma ,
 *  \f]
 *  \f[
 *    \int_\Omega \delta\phi \left( g'(\phi) \, \mathcal{H}
 *      + \frac{G_c}{c_w l_0} \, w'(\phi)
 *      + \gamma \, \langle\phi\rangle_- \right) d\Omega
 *    + \int_\Omega \frac{2 G_c l_0}{c_w} \, \nabla\delta\phi \cdot \nabla\phi \, d\Omega
 *    = 0 ,
 *  \f]
 *  with \f$w_n\f$ the moisture of the last converged step (backward
 *  Euler; the moisture equation is divided by \f$D\f$, eq. 24 of the
 *  paper), \f$\bar{q}\f$ the scaled moisture influx (zero unless a load
 *  model is added) and the history
 *  \f$\mathcal{H} = \max(\Psi_0, \max_{\tau \le t} \Psi^+)\f$. The
 *  crack density \f$w(\phi)\f$, \f$c_w\f$, \f$g(\phi)\f$, \f$\Psi_0\f$
 *  and the lower bound penalty \f$\gamma\f$ are those of
 *  PhaseFractureModel (`fractureType` at1, at2, czmLinear,
 *  czmExponential, czmCornelissen, czmHyperbolic). For a LARGE_STRAIN
 *  material \f$\boldsymbol{\varepsilon}\f$ and \f$\boldsymbol{\sigma}\f$
 *  are replaced by \f$\boldsymbol{E}\f$ and \f$\boldsymbol{S}\f$.
 *
 *  @par Discrete form
 *  With \f$\mathbf{N}, \mathbf{B}\f$ the scalar shape functions and
 *  their gradients, \f$\mathbf{B}_u\f$ the strain-displacement matrix
 *  (\f$\mathbf{B}_L(\boldsymbol{F})\f$ for large strain),
 *  \f$\mathbf{D}\f$ the degraded tangent and
 *  \f$\boldsymbol{\sigma}^+ = \partial\Psi^+ / \partial\boldsymbol{\varepsilon}\f$:
 *  \f[
 *    \mathbf{K}_{uu} = \int_\Omega \mathbf{B}_u^T \mathbf{D} \mathbf{B}_u \, d\Omega
 *      \; (+ \, \mathbf{K}_{geo}) , \qquad
 *    \mathbf{K}_{uw} = \int_\Omega \mathbf{B}_u^T
 *      \frac{\partial\boldsymbol{\sigma}}{\partial w} \mathbf{N} \, d\Omega ,
 *  \f]
 *  \f[
 *    \mathbf{K}_{ww} = \int_\Omega \left( \frac{\mathbf{N}^T \mathbf{N}}{D \, \Delta t}
 *      + \mathbf{B}^T \mathbf{B} \right) d\Omega ,
 *  \f]
 *  \f[
 *    \mathbf{K}_{\phi\phi} = \int_\Omega \left[ \left( g'' \mathcal{H}
 *      + \frac{G_c}{c_w l_0} w'' + \gamma H(-\phi) \right) \mathbf{N}^T \mathbf{N}
 *      + \frac{2 G_c l_0}{c_w} \mathbf{B}^T \mathbf{B} \right] d\Omega ,
 *  \f]
 *  with \f$\partial\boldsymbol{\sigma} / \partial w =
 *  -\alpha \mathbf{D} \boldsymbol{m}\f$ (small strain) or
 *  \f$\alpha \left( \boldsymbol{S}_e - \mathbb{D}_e (2\boldsymbol{E}
 *  + \boldsymbol{m}) / \lambda^2 \right)\f$ (large strain), and
 *  \f$\boldsymbol{m}\f$ the Voigt identity. \f$\mathbf{K}_{uw}\f$ is
 *  always assembled; \f$\mathbf{K}_{wu} = \mathbf{K}_{w\phi} = 0\f$, so
 *  the matrix is not symmetric. With `keepOffDiags = true` the
 *  remaining blocks of the consistent tangent are added:
 *  \f[
 *    \mathbf{K}_{u\phi} = \int_\Omega g' \, \mathbf{B}_u^T \boldsymbol{\sigma}^+ \mathbf{N} \, d\Omega , \quad
 *    \mathbf{K}_{\phi u} = \mathbf{K}_{u\phi}^T , \quad
 *    \mathbf{K}_{\phi w} = \int_\Omega g' \, \frac{\partial\Psi^+}{\partial w}
 *      \mathbf{N}^T \mathbf{N} \, d\Omega ,
 *  \f]
 *  the last two only in points where \f$\mathcal{H}\f$ grows. Without
 *  them (default) the iterations are a block approximation (eq. 33 of
 *  the paper), meant for the BFGS solver.
 *
 *  @par Time
 *  On ADVANCE the model advances Globdat::TIME by `dtime` if no other
 *  model or module has changed it since the last commit, and follows
 *  XActions::SET_STEP_SIZE (AdaptiveStepping), as
 *  SaturatedPorousFractureModel.
 *
 *  @par Output
 *  Tables `stress` (degraded Cauchy stress), `strain` (total small
 *  strain or Green-Lagrange strain), `history` and `moisture` (columns
 *  `w`, `alpha`, `ew`: moisture content, shrinkage coefficient and
 *  hygral strain), on nodes or elements. On COMMIT the model stores, as
 *  variables `model.<path>.meanW`, the volume average of \f$w\f$ over its
 *  elements and, with `samplePoint`, `pointW` and `pointPhi` at the node
 *  closest to that point (for a `Sample` module).
 *
 *  @par Parallel runs
 *  The model runs on any number of processes (`eagle-mpi-opt`). The
 *  integrals of `meanW` are summed over the processes. The sampled
 *  node is the closest node of all processes; it is reported by one
 *  process that owns it (the lowest rank if several nodes are equally
 *  close), and its values are sent to all processes, so that every
 *  process has the same model variables.
 *
 *  Properties:
 *
 *  | property            | meaning                                      | default |
 *  |---------------------|----------------------------------------------|---------|
 *  | `shape`             | element shape                                |         |
 *  | `material`          | a phase-field material                       |         |
 *  | `diffusivity`       | moisture diffusivity D                       |         |
 *  | `initMoisture`      | initial moisture content w0                  |         |
 *  | `shrinkCoeff`       | alpha_max                                    | 0       |
 *  | `residualMoisture`  | w_rs: no shrinkage below                     | -1e30   |
 *  | `normalMoisture`    | w_n: alpha = alpha_max above                 | w_rs    |
 *  | `dtime`             | time step                                    | 1       |
 *  | `fractureType`      | as PhaseFracture                             | at2     |
 *  | `griffithEnergy`    | fracture energy Gc                           |         |
 *  | `lengthScale`       | regularisation length l0                     |         |
 *  | `tensileStrength`   | ft (cohesive models only)                    |         |
 *  | `residualStiffness` | k, added to g(phi)                           | 1e-7    |
 *  | `penalty`           | gamma of the lower bound penalty             | auto    |
 *  | `keepOffDiags`      | assemble the u-phi and phi-w coupling blocks | false   |
 *  | `samplePoint`       | coordinates of the sampled point             | none    |
 *
 *  Example (units N, mm, s):
 *
 *  @code
 *    soil = "MoistureFracture"
 *    {
 *      elements = "SoilElems";
 *      shape    = { type = "Quad8"; intScheme = "Gauss3*Gauss3"; };
 *      material = { type = "BourdinPhase"; state = "PLANE_STRAIN";
 *                   young = 4.0; poisson = 0.3; };
 *
 *      diffusivity      = 3.0e-4;
 *      initMoisture     = 0.49;
 *      shrinkCoeff      = 0.04;
 *      residualMoisture = 0.205;
 *      normalMoisture   = 0.32;
 *      dtime            = 300.;
 *
 *      fractureType     = "at2";
 *      griffithEnergy   = 0.24e-3;
 *      lengthScale      = 1.0;
 *      samplePoint      = [ 147.5, 6.0 ];
 *    };
 *  @endcode
 */

class MoistureFractureModel : public Model
{
 public:

  typedef MoistureFractureModel Self;   ///< This class
  typedef Model                 Super;  ///< Base class

  static const char* DOF_NAMES[3];          ///< Displacement DOF names
  static const char* MOIST_NAME;            ///< Moisture change DOF name
  static const char* PHI_NAME;              ///< Phase-field DOF name
  static const char* SHAPE_PROP;            ///< Property key for element shape
  static const char* MATERIAL_PROP;         ///< Property key for material model
  static const char* DIFFUSIVITY_PROP;      ///< "diffusivity"
  static const char* INIT_MOISTURE_PROP;    ///< "initMoisture"
  static const char* SHRINK_COEFF_PROP;     ///< "shrinkCoeff"
  static const char* RES_MOISTURE_PROP;     ///< "residualMoisture"
  static const char* NORMAL_MOISTURE_PROP;  ///< "normalMoisture"
  static const char* DTIME_PROP;            ///< "dtime"
  static const char* FRACTURE_TYPE_PROP;    ///< "fractureType"
  static const char* GRIFFITH_ENERGY_PROP;  ///< "griffithEnergy"
  static const char* LENGTH_SCALE_PROP;     ///< "lengthScale"
  static const char* TENSILE_STRENGTH_PROP; ///< "tensileStrength"
  static const char* RESIDUAL_STIFF_PROP;   ///< "residualStiffness"
  static const char* PENALTY_PROP;          ///< "penalty"
  static const char* KEEP_OFF_DIAGS_PROP;   ///< "keepOffDiags"
  static const char* SAMPLE_POINT_PROP;     ///< "samplePoint"
  static const char* STRESS_NAMES[4][6];    ///< Voigt component names per rank

  /// Phase-field fracture model (as PhaseFractureModel)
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
   * @brief Constructs a `MoistureFractureModel` instance.
   *
   * @param[in] name    Model instance name.
   * @param[in] conf    Configuration properties written by the model.
   * @param[in] props   User-supplied input properties.
   * @param[in] globdat Global simulation database.
   */
  MoistureFractureModel
  ( const String&     name,
    const Properties& conf,
    const Properties& props,
    const Properties& globdat );

  /**
   * @brief Configures the material, the moisture and the fracture
   *        parameters.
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
   * @brief Degradation function and its derivatives (as
   *        PhaseFractureModel::getDegradation()).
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

  /**
   * @brief Shrinkage coefficient alpha(w).
   */
  double getShrinkCoeff
  ( const double      w ) const;

  /**
   * @brief Hygral strain eps_w(w) = int_{w0}^{w} alpha.
   */
  double getHygralStrain
  ( const double      w ) const;

 protected:

  /**
   * @brief Protected destructor; managed via reference counting.
   */
  virtual ~MoistureFractureModel();

 private:

  /**
   * @brief Assembles the tangent matrix and the internal force vector.
   *
   * @param[out] mbuilder Matrix builder; `nullptr` for the internal
   *                      force vector only.
   * @param[out] force    Internal force vector.
   * @param[in]  state    Current state vector.
   * @param[in]  state0   State vector of the last converged step.
   */
  void getMatrix_
  ( Ref<MatrixBuilder> mbuilder,
    const Vector&      force,
    const Vector&      state,
    const Vector&      state0 );

  /**
   * @brief Assembles the (consistent) mass matrix of the displacements.
   */
  void getMatrix2_
  ( MatrixBuilder& mbuilder );

  /**
   * @brief Strain and B-matrix in one integration point (as
   *        PhaseFractureModel).
   *
   * Small strain: strain = B u. Large strain: Green-Lagrange strain and
   * B_L(F), with F the deformation gradient (output).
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
   * @brief Degraded stress and tangent with the hygral strain removed.
   *
   * @param[out] stress  Degraded stress (2nd Piola-Kirchhoff for large
   *                     strain)
   * @param[out] stiff   Degraded tangent d stress / d strain
   * @param[out] stressP sigma+ = d Psi+ / d strain
   * @param[out] dStress d stress / d w
   * @param[out] dPsi    d Psi+ / d w
   * @param[in]  strain  Total strain (small or Green-Lagrange)
   * @param[in]  w       Moisture content
   * @param[in]  g       Degradation g(phi)
   * @param[in]  ipoint  Material point
   *
   * @return The crack driving energy Psi+ (per unit reference volume).
   */
  double getHygroStress_
  ( Vector&           stress,
    Matrix&           stiff,
    Vector&           stressP,
    Vector&           dStress,
    double&           dPsi,
    const Vector&     strain,
    const double      w,
    const double      g,
    const idx_t       ipoint ) const;

  /**
   * @brief Finds the node closest to @p point over all processes and
   *        sets sampleNode_ on the process that reports it.
   */
  void findSampleNode_
  ( const Vector&     point,
    const Properties& globdat );

  /**
   * @brief Stores meanW, pointW and pointPhi as model variables, the
   *        same on all processes.
   */
  void setVariables_
  ( const Properties& globdat );

  /**
   * @brief Populates post-processing tables requested via `params`.
   *
   * Supported tables: `stress`, `strain`, `history` and `moisture`, on
   * either nodes (smoothed) or elements (integration-point average).
   */
  bool getTable_
  ( const Properties& params,
    const Properties& globdat );

  /// Data written by getPostData_
  enum PostData
  {
    STRESS,   ///< Cauchy stress
    STRAIN,   ///< small strain or Green-Lagrange strain
    HISTORY,  ///< history field H
    MOISTURE  ///< w, alpha(w), eps_w(w)
  };

  /// @brief Add the stress, averaged to nodes, to @p table.
  void getStress_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /// @brief Add the stress, averaged to elements, to @p table.
  void getElemStress_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /// @brief Add the strain, averaged to nodes, to @p table.
  void getStrain_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /// @brief Add the strain, averaged to elements, to @p table.
  void getElemStrain_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /// @brief Add the history field H, averaged to nodes, to @p table.
  void getHistory_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /// @brief Add the history field H, averaged to elements, to @p table.
  void getElemHistory_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /// @brief Add the moisture state, averaged to nodes, to @p table.
  void getMoisture_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /// @brief Add the moisture state, averaged to elements, to @p table.
  void getElemMoisture_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /**
   * @brief Shared implementation of the eight table functions above.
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

  /// @brief Sets the time step from XActions::SET_STEP_SIZE.
  void setStepSize_
  ( const Properties& params,
    const Properties& globdat );

  /** @name Time handling (as SaturatedPorousFractureModel) */
  ///@{
  void initTime_    ( const Properties& globdat );
  void advanceTime_ ( const Properties& globdat );
  void commitTime_  ( const Properties& globdat );
  void cancelTime_  ( const Properties& globdat );
  ///@}

  /// @brief Integral of alpha(w) from @p a to @p b (a <= b).
  double getShrinkInt_
  ( const double      a,
    const double      b ) const;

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
  IdxVector                  dofTypes_;      ///< Displacement types, dw, phi
  IdxVector                  dispTypes_;     ///< Displacement DOF types (view of dofTypes_)
  IdxVector                  moistTypes_;    ///< Moisture DOF type (view of dofTypes_)
  IdxVector                  phiTypes_;      ///< Phase-field DOF type (view of dofTypes_)

  Ref<PhaseFractureMaterial> material_;      ///< Phase-field material

  bool                       largeStrain_;   ///< Total Lagrangian kinematics
  bool                       axisym_;        ///< Axisymmetric formulation

  ShapeGradsFunc             getShapeGrads_; ///< Small strain B-matrix helper
  BMatrixLinFunc             getBMatrixLin_; ///< Large strain B_L(F) helper
  ShapeFunc                  getShapeFuncs_; ///< N-matrix helper

  SparseArray<int, 2>        ipMpMap_;       ///< Integration point -> material point

  bool                       keepOffDiags_;  ///< Assemble the coupling blocks (default false)

  // Moisture parameters

  double                     diffusivity_;   ///< Moisture diffusivity D
  double                     w0_;            ///< Initial moisture content
  double                     alphaMax_;      ///< Largest shrinkage coefficient
  double                     wrs_;           ///< Residual moisture content
  double                     wn_;            ///< Normal moisture content
  double                     dtime_;         ///< Time step
  Vector                     voigtId_;       ///< Voigt identity m (xx, yy, zz)

  // Fracture parameters (as PhaseFractureModel)

  FractureType               fracType_;      ///< Fracture model
  double                     gc_;            ///< Griffith fracture energy
  double                     l0_;            ///< Length scale
  double                     sigmaT_;        ///< Tensile strength (cohesive)
  double                     resStiff_;      ///< Residual stiffness k
  double                     penalty_;       ///< Lower bound penalty gamma

  double                     cw_;    ///< Normalization constant cw of w(phi)
  double                     eta_;   ///< Linear part of w(phi): 1 (AT1), 0 (AT2), 2 (cohesive)
  double                     p_;     ///< Exponent p of the degradation g(phi)
  double                     a1_;    ///< Degradation parameter a1
  double                     a2_;    ///< Degradation parameter a2
  double                     a3_;    ///< Degradation parameter a3
  double                     psi0_;  ///< Initial history (threshold) Psi0

  // Output and time

  bool                       hasSample_;     ///< A samplePoint is given
  idx_t                      sampleNode_;    ///< Sampled node, on the process
                                             ///< that reports it (else -1)
  double                     lastTime_;      ///< Time of the last commit
  bool                       ownTime_;       ///< This model advanced the time

  Vector                     hist0_;         ///< History H, last converged step
  Vector                     hist_;          ///< History H, current iteration
};

#endif
