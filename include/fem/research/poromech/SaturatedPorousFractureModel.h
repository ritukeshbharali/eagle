/** @file SaturatedPorousFractureModel.h
 *  @brief Saturated porous media model with phase-field fracture.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 22 April 2022
 *
 *  @note: Stiffness matrix is unsymmetric. Choose linear solver
 *         accordingly.
 *
 *  Updates (when, what and who)
 *     - [19 May 2022] Corrected the expression for the storage
 *       term, Sto (RB) [BUG FIX!]
 *
 *     - [19 October 2022] Updated to a mass conserving scheme. (RB)
 *
 *     - [24 May 2023] Added randomly distributed porosity, arc
 *       -length mode, phase-field specific BFGS mode features (RB)
 *       (the random porosity was removed in eagle, see below)
 *
 *     - [25 December 2023] removed getIntForce_, getMatrix_ returns
 *       the internal force if mbuilder = nullptr. Eliminates code
 *       duplication. (RB)
 *
 *     - [12 January 2024] Added fracture permeability, dynamic
 *       viscosity, and an interpolated permeability type. Fracture
 *       permeability, dynamic viscosity can also be used as upper
 *       bounds of the fracture permeability in cubicPerm and
 *       cubicIsoPerm cases. Finally, unused variables and assembly
 *       of blocks are cleaned up. (RB)
 *
 *     - [20 December 2026] Ported to eagle: eagle PhaseFractureMaterial
 *       interface (updateDegraded), small strain only, no axisymmetry,
 *       DOF names `ux`, `uy`, `uz`, `p` and `phi`, eagle table layout
 *       (stress, strain and history on nodes or elements). The history
 *       is restored on CANCEL. Removed the random porosity
 *       (`randPorosity`, `generateNewSeed`: the random numbers were
 *       never used), the unused element removal, strain storage and
 *       TbFiller output. The cubic permeability no longer divides by
 *       a zero phase-field gradient. (RB)
 *
 *     - [20 December 2026] Corrected the derivative of the storage
 *       coefficient with respect to the phase field (fracPorosity):
 *       dSto = dn/Kf - dn/Ks (the falcon version added alpha/Ks).
 *       The time is advanced on ADVANCE, once per step, and only if no
 *       stepper does it (it was advanced on COMMIT, twice per step
 *       under AdaptiveStepping). MPI: the dissipation and the
 *       arc-length function are summed over the processes, the
 *       arc-length Jacobian and the unit load are exchanged on the
 *       borders. (RB)
 */

#ifndef SATURATED_POROUS_FRACTURE_MODEL_H
#define SATURATED_POROUS_FRACTURE_MODEL_H

/* Include jem and jive headers */

#include <jem/base/Array.h>
#include <jem/base/System.h>
#include <jem/numeric/algebra/matmul.h>
#include <jem/numeric/algebra/MatmulChain.h>
#include <jem/numeric/sparse/utilities.h>
#include <jem/util/Properties.h>
#include <jive/util/utilities.h>
#include <jive/util/XTable.h>
#include <jive/util/XDofSpace.h>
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
#include "materials/research/phasefield/PhaseFractureMaterial.h"

using namespace jem;

using jem::numeric::matmul;
using jem::numeric::MatmulChain;
using jem::util::SparseArray;
using jem::util::Properties;
using jive::Vector;
using jive::IdxVector;
using jive::IntMatrix;
using jive::Matrix;
using jive::Cubix;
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

typedef ElementSet             ElemSet;    ///< Element set
typedef ElementGroup           ElemGroup;  ///< Element group


//=======================================================================
//   class SaturatedPorousFractureModel
//=======================================================================

/**
 * @brief Saturated porous medium with unified phase-field fracture
 *        (hydraulic fracturing), small strain.
 *
 * Fields: displacement \f$\boldsymbol{u}\f$, pore pressure \f$p\f$ and
 * phase field \f$\phi\f$, all with the same (Lagrange) interpolation.
 * Backward Euler in time, with the step size `dtime`.
 *
 * @par Weak form
 * \f[
 *   \int_\Omega \delta\boldsymbol{\varepsilon} :
 *     \left( \boldsymbol{\sigma}(\boldsymbol{\varepsilon}, \phi)
 *            - \alpha p \mathbf{I} \right) d\Omega
 *   - \int_\Omega \delta\boldsymbol{u} \cdot \rho \boldsymbol{g} \, d\Omega
 *   = \int_{\Gamma_t} \delta\boldsymbol{u} \cdot \bar{\boldsymbol{t}} \, d\Gamma ,
 * \f]
 * \f[
 *   \int_\Omega \delta p \, \frac{S (p - p_0)
 *       + \alpha (\varepsilon_v - \varepsilon_{v,0})}{\Delta t} \, d\Omega
 *   + \int_\Omega \nabla\delta p \cdot \mathbf{K}
 *       \left( \nabla p - \rho_f \boldsymbol{g} \right) d\Omega
 *   = \int_{\Gamma_q} \delta p \, \bar{q} \, d\Gamma ,
 * \f]
 * \f[
 *   \int_\Omega \delta\phi \left( \frac{G_c}{c_w \ell} w'(\phi)
 *       + g'(\phi) \mathcal{H} \right) d\Omega
 *   + \int_\Omega \frac{2 G_c \ell}{c_w} \nabla\delta\phi \cdot \nabla\phi \, d\Omega = 0 ,
 * \f]
 * with \f$\boldsymbol{\sigma} = g(\phi) \boldsymbol{\sigma}^+ +
 * \boldsymbol{\sigma}^-\f$ from the phase-field material,
 * \f$\mathcal{H} = \max(\Psi^+, \mathcal{H}_0, \Psi_0)\f$ the history
 * field, \f$S = (\alpha - n)/K_s + n/K_f\f$ the storage coefficient
 * and \f$\mathbf{K}\f$ the permeability (`permType`). The mixture
 * density is \f$\rho = n \rho_f + (1-n) \rho_s\f$ and
 * \f$\boldsymbol{g} = -g \boldsymbol{e}_{rank}\f$ if `gravity = true`.
 *
 * The fracture types (`at1`, `at2`, `czmLinear`, `czmExponential`,
 * `czmCornelissen`, `czmHyperbolic`) give \f$g(\phi)\f$,
 * \f$w(\phi)\f$, \f$c_w\f$ and \f$\Psi_0\f$ as in PhaseFractureModel.
 *
 * @par Permeability (`permType`)
 * | type                | permeability                                        |
 * |---------------------|-----------------------------------------------------|
 * | `fixedIsoPerm`      | \f$\kappa/\mu \, \mathbf{I}\f$                      |
 * | `volStrainPerm`     | increases with the volumetric strain               |
 * | `tensileStrainPerm` | increases with the smallest positive principal strain |
 * | `interpolatedPerm`  | \f$\kappa/\mu \, \mathbf{I}\f$ + \f$25 (\phi-0.8)^2 \kappa_f/\mu_f \, \mathbf{I}\f$ for \f$\phi > 0.8\f$ |
 * | `cubicIsoPerm`      | cubic law \f$w^2/(12\mu)\f$ with the crack opening from the strain, for \f$\phi > 0.8\f$ |
 * | `cubicPerm`         | as `cubicIsoPerm`, without flow normal to the crack |
 *
 * With `boundPerm = true` the cubic law permeability is bounded by
 * `fracIntrinPerm` / `fracFluidVisc`.
 *
 * @par Arc-length mode
 * With `arcLenMode = true` the model answers GET_ARC_FUNC (dissipated
 * energy \f$\int (g(\phi_0) - g(\phi)) \Psi^+\f$) and GET_UNIT_LOAD
 * (the time derivative of the mass balance), for the time step
 * computing TSArclenModule (`FlexArclen` with `timeStepBased = true`)
 * together with the `ConstLoadArclen` model. It also sets
 * XProps::FE_DISSIPATION in the global database after each assembly.
 *
 * @par Time
 * On ADVANCE the model advances Globdat::TIME by `dtime` (and sets
 * Globdat::OLD_TIME), unless the time was already changed since the
 * last commit: then a stepper (such as AdaptiveStepping) or another
 * model owns it. The time follows SET_STEP_SIZE within the step and is
 * restored on CANCEL. So `t` can be used in the control module, the
 * Paraview module writes time stamps, and the time is advanced once per
 * step with any solver.
 *
 * @par Input
 * @code
 *   bulk = "SaturatedPorousFracture"
 *   {
 *     elements = "DomainElems";
 *     shape    = { type = "Triangle3"; intScheme = "Gauss1"; };
 *     material = { type = "MiehePhase"; ... };   // small strain phase-field material
 *
 *     intrinPerm     = 1.e-12;   fluidVisc     = 0.001;
 *     fracIntrinPerm = 1.e-09;   fracFluidVisc = 0.001;
 *     solidStiff     = 1.e+09;   fluidStiff    = 4.e+07;
 *     porosity       = 0.3;      biotCoeff     = 1.0;
 *     dtime          = 0.001;
 *     gravity        = false;    rhoSolid = 2000.;  rhoFluid = 1000.;
 *     permType       = "cubicIsoPerm";
 *     boundPerm      = true;
 *     fracPorosity   = false;    // porosity grows to 1 for phi > 0.8
 *     keepOffDiags   = true;     // assemble the phase-field coupling blocks
 *     arcLenMode     = true;
 *     convexify      = false;    // degrade with phi of the last step
 *
 *     fractureType    = "at2";
 *     griffithEnergy  = 1.;
 *     lengthScale     = 0.05;
 *     tensileStrength = 0.0;     // only for the cohesive types
 *   };
 * @endcode
 */
class SaturatedPorousFractureModel : public Model
{
 public:

  typedef SaturatedPorousFractureModel     Self;   ///< This class
  typedef Model                            Super;  ///< Base class

  static const char*        DOF_NAMES[3];          ///< Displacement DOF names
  static const char*        PRES_NAME;             ///< Pressure DOF name, "p"
  static const char*        PHI_NAME;              ///< Phase-field DOF name, "phi"
  static const char*        SHAPE_PROP;            ///< "shape"
  static const char*        MATERIAL_PROP;         ///< "material"
  static const char*        STRESS_NAMES[4][6];    ///< Voigt component names per rank

  static const char*        KEEP_OFF_DIAGS_PROP;   ///< "keepOffDiags"
  static const char*        ARCLEN_MODE_PROP;      ///< "arcLenMode"
  static const char*        CONVEXIFY_PROP;        ///< "convexify"

  static const char*        INTRIN_PERM_PROP;      ///< "intrinPerm"
  static const char*        FLUID_VISC_PROP;       ///< "fluidVisc"
  static const char*        FRAC_INTRIN_PERM_PROP; ///< "fracIntrinPerm"
  static const char*        FRAC_FLUID_VISC_PROP;  ///< "fracFluidVisc"
  static const char*        SOLID_STIFF_PROP;      ///< "solidStiff"
  static const char*        FLUID_STIFF_PROP;      ///< "fluidStiff"
  static const char*        POROSITY_PROP;         ///< "porosity"
  static const char*        BIOT_COEFF_PROP;       ///< "biotCoeff"
  static const char*        DTIME_PROP;            ///< "dtime"
  static const char*        SOLID_DENSITY_PROP;    ///< "rhoSolid"
  static const char*        FLUID_DENSITY_PROP;    ///< "rhoFluid"
  static const char*        GRAVITY_PROP;          ///< "gravity"
  static const char*        FRACTURE_POROSITY_PROP;///< "fracPorosity"

  static const char*        PERM_TYPE_PROP;        ///< "permType"
  static const char*        FIXED_ISO_PERM;        ///< "fixedIsoPerm"
  static const char*        VOL_STRAIN_PERM;       ///< "volStrainPerm"
  static const char*        TENSILE_STRAIN_PERM;   ///< "tensileStrainPerm"
  static const char*        CUBIC_PERM;            ///< "cubicPerm"
  static const char*        CUBIC_ISO_PERM;        ///< "cubicIsoPerm"
  static const char*        INTERPOLATED_PERM;     ///< "interpolatedPerm"
  static const char*        BOUND_PERM_PROP;       ///< "boundPerm"

  static const char*        FRACTURE_TYPE_PROP;    ///< "fractureType"
  static const char*        GRIFFITH_ENERGY_PROP;  ///< "griffithEnergy"
  static const char*        LENGTH_SCALE_PROP;     ///< "lengthScale"
  static const char*        TENSILE_STRENGTH_PROP; ///< "tensileStrength"

  static const char*        BRITTLE_AT1;           ///< "at1"
  static const char*        BRITTLE_AT2;           ///< "at2"
  static const char*        LINEAR_CZM;            ///< "czmLinear"
  static const char*        EXPONENTIAL_CZM;       ///< "czmExponential"
  static const char*        CORNELISSEN_CZM;       ///< "czmCornelissen"
  static const char*        HYPERBOLIC_CZM;        ///< "czmHyperbolic"

  /**
   * @brief Constructor.
   *
   * @param[in] name    Model name.
   * @param[in] conf    Configuration properties written by the model.
   * @param[in] props   User-supplied input properties.
   * @param[in] globdat Global database.
   */
                            SaturatedPorousFractureModel

    ( const String&           name,
      const Properties&       conf,
      const Properties&       props,
      const Properties&       globdat );

  /// @brief Configure the material and the fracture constants.
  virtual void              configure

    ( const Properties&       props,
      const Properties&       globdat ) override;

  /// @brief Write the configuration of the material.
  virtual void              getConfig

    ( const Properties&       conf,
      const Properties&       globdat )  const override;

  /**
   * @brief Handle the actions GET_MATRIX0, GET_INT_VECTOR,
   *        GET_MATRIX2, INIT, ADVANCE, COMMIT, CANCEL, GET_TABLE,
   *        XActions::SET_STEP_SIZE and, with `arcLenMode`,
   *        GET_ARC_FUNC and GET_UNIT_LOAD.
   */
  virtual bool              takeAction

    ( const String&           action,
      const Properties&       params,
      const Properties&       globdat ) override;


 protected:

  virtual                  ~SaturatedPorousFractureModel  ();


 private:

  /**
   * @brief Assemble the tangent matrix (if @p mbuilder is not null)
   *        and the internal force vector; computes diss_.
   */
  void                      getMatrix_

    ( Ref<MatrixBuilder>      mbuilder,
      const Vector&           force,
      const Vector&           state,
      const Vector&           state0 );

  /// @brief Assemble the consistent mass matrix (displacement DOFs).
  void                      getMatrix2_

    ( MatrixBuilder&          mbuilder );

  /// @brief Arc-length function: the dissipated energy and its derivative.
  void                      getArcFunc_

    ( const Properties&       params,
      const Properties&       globdat );

  /// @brief Unit load of the time step computing arc-length solver.
  void                      getUnitLoad_

    ( const Properties&       params,
      const Properties&       globdat );

  /// @brief Tie the mid-side pressure DOFs of quadratic elements.
  void                      setTaylorHoodConstraints_

    ( Constraints&            cons );

  /// @brief Fill the `stress`, `strain` and `history` tables.
  bool                      getTable_

    ( const Properties&       params,
      const Properties&       globdat );

  /**
   * @brief Add stresses (degraded, effective), strains or the history
   *        field to a node or element table; the caller divides by
   *        the weights.
   *
   * @param what  0: stress, 1: strain, 2: history
   */
  void                      getPostData_

    ( XTable&                 table,
      const Vector&           weights,
      const int               what,
      const bool              nodal,
      const Properties&       globdat );

  /// @brief Degradation function g(phi) and its first two derivatives.
  void                      getDegradation_

    ( double&                 g,
      double&                 dg,
      double&                 ddg,
      const double            pf )                const;

  /// @brief Map (element, integration point) to material points.
  void                      initializeIPMPMap_ ();

  /// @brief Set the time step from XProps::STEP_SIZE (and the time,
  ///        in a step whose time this model advanced).
  void                      setStepSize_

    ( const Properties&       params,
      const Properties&       globdat );

  /// @brief INIT: the time is zero unless it is already set.
  void                      initTime_

    ( const Properties&       globdat );

  /// @brief ADVANCE: advance the time by dtime if nothing else did.
  void                      advanceTime_

    ( const Properties&       globdat );

  /// @brief COMMIT: accept the time of the step.
  void                      commitTime_

    ( const Properties&       globdat );

  /// @brief CANCEL: restore the time of the last committed step.
  void                      cancelTime_

    ( const Properties&       globdat );


 private:

  Assignable<ElemGroup>     egroup_;       ///< Element group
  Assignable<ElemSet>       elems_;        ///< Elements of the group
  Assignable<NodeSet>       nodes_;        ///< Nodes of the elements

  int                       rank_;         ///< Spatial dimension

  Ref<IShape>               shape_;        ///< Element shape

  Ref<XDofSpace>            dofs_;         ///< DOF space
  IdxVector                 dofTypes_;     ///< All DOF types
  IdxVector                 dispTypes_;    ///< Displacement DOF types (view)
  IdxVector                 presTypes_;    ///< Pressure DOF type (view)
  IdxVector                 phiTypes_;     ///< Phase-field DOF type (view)

  Ref<PhaseFractureMaterial> material_;    ///< Small strain phase-field material

  ShapeGradsFunc            getShapeGrads_; ///< B-matrix function
  ShapeFunc                 getShapeFuncs_; ///< N-matrix function

  SparseArray <int, 2>      ipMpMap_;      ///< (element, ip) -> material point

  // Poromechanics parameters

  double                    kappa_;        ///< Intrinsic permeability of the bulk
  double                    mu_;           ///< Dynamic viscosity of the fluid
  double                    kappaFrac_;    ///< Intrinsic permeability of the fracture
  double                    muFrac_;       ///< Dynamic viscosity in the fracture
  double                    Ks_;           ///< Bulk modulus of the solid grains
  double                    Kf_;           ///< Bulk modulus of the fluid
  double                    n0_;           ///< Porosity
  double                    alpha_;        ///< Biot coefficient
  double                    dtime_;        ///< Time step
  double                    rhoS_;         ///< Density of the solid
  double                    rhoF_;         ///< Density of the fluid
  String                    permType_;     ///< Permeability type
  bool                      boundPerm_;    ///< Bound the cubic law permeability
  bool                      fracPorosity_; ///< Porosity grows in the fracture

  bool                      gravity_;      ///< Gravity on/off
  double                    g_;            ///< Gravitational acceleration
  Vector                    gVec_;         ///< Gravity vector
  double                    Keff_;         ///< kappa / mu
  double                    KeffFrac_;     ///< kappaFrac / muFrac
  Vector                    voigtDiv_;     ///< Voigt form of the identity

  bool                      keepOffDiags_; ///< Assemble the phase-field coupling blocks
  bool                      arcLenMode_;   ///< Answer the arc-length actions

  // Phase-field fracture

  String                    fracType_;     ///< Fracture type
  double                    gc_;           ///< Griffith fracture energy
  double                    l0_;           ///< Length scale
  double                    sigmaT_;       ///< Tensile strength (cohesive types)
  bool                      convexify_;    ///< Degrade with the old phase field

  double                    cw_;           ///< Normalization constant
  double                    p_;            ///< Exponent of g
  double                    eta_;          ///< w(phi) = eta phi + (1-eta) phi^2
  double                    a1_;           ///< Constant of g
  double                    a2_;           ///< Constant of g
  double                    a3_;           ///< Constant of g
  double                    Psi0_;         ///< Threshold energy

  double                    diss_;         ///< Dissipated energy of the step (all processes)

  double                    lastTime_;     ///< Time of the last committed step
  bool                      ownTime_;      ///< This model advanced the time of the current step

  Vector                    hist0_;        ///< History field of the last converged step
  Vector                    hist_;         ///< History field of the current iteration
};

#endif
