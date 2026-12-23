/** @file SaturatedPorousModel.h
 *  @brief Saturated porous media model.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 04 March 2022
 *
 *  @note Stiffness matrix is symmetric (see the update of 14 March
 *        2022), so `matrix.symmetric = true` may be used.
 *
 *  Updates (when, what and who)
 *     - [11 March 2022] added option for perturbation
 *       based numerical stabilization (RB),
 *       DOI: 10.1002/nme2295 (not in this version, nor in the
 *       falcon version it was ported from)
 *
 *     - [14 March 2022] modified pressure equation to
 *       obtain a symmetric stiffness matrix (RB)
 *
 *     - [22 March 2022] time step-size (dtime) can be
 *       modified by the solver that throws an action
 *       XImpActParams::SET_STEP_SIZE. An example would
 *       be the AdaptiveSteppingModule. (RB)
 *
 *     - [05 July 2022] added getIntForce_ to compute
 *       internal force, required by quasi-Newton/line
 *       search algorithms. (RB)
 *
 *     - [27 December 2023] removed getIntForce_,
 *       getMatrix_ returns the internal force if
 *       mbuilder = nullptr. Eliminates duplicate code. (RB)
 *
 *     - [20 December 2026] Ported to eagle: eagle Material interface
 *       (small strain materials only, no axisymmetry), DOF names
 *       `ux`, `uy`, `uz` and `p`, eagle table layout (getPostData_,
 *       nodal and element stress/strain). The pressure-pressure block
 *       is now also computed for GET_INT_VECTOR (it was used in the
 *       internal force without being computed). Removed the unused
 *       element removal (isActive_), strain storage and TbFiller
 *       output. The mass matrix uses the material density. (RB)
 *
 *     - [20 December 2026] The model advances the time (Globdat::TIME,
 *       OLD_TIME) by dtime on ADVANCE, once per step and only if no
 *       stepper does it; before, the time stayed zero under Nonlin. (RB)
 *
 *     - [21 December 2026] discrete form (force vectors and tangent
 *       blocks) in the docstring (MathJax). (RB)
 */

#ifndef SATURATED_POROUS_MODEL_H
#define SATURATED_POROUS_MODEL_H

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
#include "materials/research/Material.h"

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
//   class SaturatedPorousModel
//=======================================================================

/**
 * @brief Fully saturated porous medium (solid and fluid), small strain.
 *
 * Biot consolidation without gravity, implicit (backward Euler) in
 * time with the step size `dtime`.
 *
 * @par Time
 * On ADVANCE the model advances Globdat::TIME by `dtime` (and sets
 * Globdat::OLD_TIME), unless the time was already changed since the
 * last commit: then a stepper (such as AdaptiveStepping) or another
 * model owns it. The time follows SET_STEP_SIZE within the step and is
 * restored on CANCEL. The material gets these times.
 *
 * @par Weak form
 * Find the displacement \f$\boldsymbol{u}\f$ and the pore pressure
 * \f$p\f$ such that, for all admissible \f$\delta\boldsymbol{u}\f$ and
 * \f$\delta p\f$,
 * \f[
 *   \int_\Omega \delta\boldsymbol{\varepsilon} :
 *     \left( \boldsymbol{\sigma}'(\boldsymbol{\varepsilon})
 *            - \alpha p \mathbf{I} \right) d\Omega
 *   = \int_{\Gamma_t} \delta\boldsymbol{u} \cdot \bar{\boldsymbol{t}} \, d\Gamma ,
 * \f]
 * \f[
 *   - \int_\Omega \delta p \left( S (p - p_0)
 *       + \alpha \, \nabla\cdot(\boldsymbol{u} - \boldsymbol{u}_0) \right) d\Omega
 *   - \Delta t \int_\Omega \frac{\kappa}{\mu} \nabla\delta p \cdot \nabla p \, d\Omega
 *   = - \Delta t \int_{\Gamma_q} \delta p \, \bar{q} \, d\Gamma ,
 * \f]
 * with the storage coefficient
 * \f$S = \phi / K_f + (\alpha - \phi) / K_s\f$. The pressure equation
 * is multiplied by \f$-\Delta t\f$, which makes the tangent symmetric.
 *
 * @par Discrete form
 * With the displacement matrices \f$\mathbf{N}_u, \mathbf{B}_u\f$, the
 * pressure shape functions \f$\mathbf{N}\f$ and gradients
 * \f$\mathbf{B}\f$, the nodal values \f$\mathbf{a}\f$ (displacements)
 * and \f$\mathbf{p}\f$ (pressures), the Voigt identity
 * \f$\boldsymbol{m}\f$ and the material tangent \f$\mathbf{D}\f$, the
 * internal force vectors are
 * \f[
 *   \mathbf{f}_u = \int_\Omega \mathbf{B}_u^T
 *     \left( \boldsymbol{\sigma}' - \alpha p \, \boldsymbol{m} \right) d\Omega ,
 * \f]
 * \f[
 *   \mathbf{f}_p = - \int_\Omega \mathbf{N}^T \left( S (p - p_0)
 *       + \alpha \, \boldsymbol{m}^T \mathbf{B}_u (\mathbf{a} - \mathbf{a}_0) \right) d\Omega
 *     - \Delta t \int_\Omega \frac{\kappa}{\mu} \mathbf{B}^T \mathbf{B} \, \mathbf{p} \, d\Omega ,
 * \f]
 * and the blocks of the (symmetric) tangent matrix
 * \f[
 *   \mathbf{K}_{uu} = \int_\Omega \mathbf{B}_u^T \mathbf{D} \mathbf{B}_u \, d\Omega , \qquad
 *   \mathbf{K}_{up} = \mathbf{K}_{pu}^T = - \alpha \int_\Omega \mathbf{B}_u^T \boldsymbol{m} \mathbf{N} \, d\Omega ,
 * \f]
 * \f[
 *   \mathbf{K}_{pp} = - \int_\Omega \left( S \, \mathbf{N}^T \mathbf{N}
 *     + \Delta t \, \frac{\kappa}{\mu} \mathbf{B}^T \mathbf{B} \right) d\Omega .
 * \f]
 * For solvers that ask for it, the mass matrix of the displacements is
 * \f$\mathbf{M} = \int_\Omega \rho \, \mathbf{N}_u^T \mathbf{N}_u \, d\Omega\f$,
 * with \f$\rho\f$ the density of the material.
 *
 * @par Taylor-Hood elements
 * With quadratic shapes (Line3, Triangle6, Quad8, Tet10, Hex20) the
 * pressure of the mid-side nodes is tied to the corner nodes, so the
 * pressure is linear.
 *
 * @par Input
 * @code
 *   bulk = "SaturatedPorous"
 *   {
 *     elements   = "DomainElems";
 *     shape      = { type = "Quad8"; intScheme = "Gauss2*Gauss2"; };
 *     material   = { type = "Hooke"; ... };   // small strain material
 *
 *     intrinPerm = 1.0e-14;   // intrinsic permeability kappa
 *     fluidVisc  = 0.0089;    // dynamic viscosity mu
 *     solidStiff = 1.0e+10;   // bulk modulus of the grains Ks
 *     fluidStiff = 2.0e+09;   // bulk modulus of the fluid Kf
 *     porosity   = 0.375;     // porosity phi
 *     biotCoeff  = 1.0;       // Biot coefficient alpha
 *     dtime      = 9.1225;    // time step (changed by SET_STEP_SIZE)
 *   };
 * @endcode
 *
 * DOFs: `ux`, `uy`, `uz` (rank) and `p`.
 */
class SaturatedPorousModel : public Model
{
 public:

  typedef SaturatedPorousModel     Self;   ///< This class
  typedef Model                    Super;  ///< Base class

  static const char*        DOF_NAMES[3];        ///< Displacement DOF names
  static const char*        PRES_NAME;           ///< Pressure DOF name, "p"
  static const char*        SHAPE_PROP;          ///< "shape"
  static const char*        MATERIAL_PROP;       ///< "material"
  static const char*        STRESS_NAMES[4][6];  ///< Voigt component names per rank

  static const char*        INTRIN_PERM_PROP;    ///< "intrinPerm"
  static const char*        FLUID_VISC_PROP;     ///< "fluidVisc"
  static const char*        SOLID_STIFF_PROP;    ///< "solidStiff"
  static const char*        FLUID_STIFF_PROP;    ///< "fluidStiff"
  static const char*        POROSITY_PROP;       ///< "porosity"
  static const char*        BIOT_COEFF_PROP;     ///< "biotCoeff"
  static const char*        DTIME_PROP;          ///< "dtime"

  /**
   * @brief Constructor.
   *
   * @param[in] name    Model name.
   * @param[in] conf    Configuration properties written by the model.
   * @param[in] props   User-supplied input properties.
   * @param[in] globdat Global database.
   */
                            SaturatedPorousModel

    ( const String&           name,
      const Properties&       conf,
      const Properties&       props,
      const Properties&       globdat );

  /// @brief Configure the material.
  virtual void              configure

    ( const Properties&       props,
      const Properties&       globdat ) override;

  /// @brief Write the configuration of the material.
  virtual void              getConfig

    ( const Properties&       conf,
      const Properties&       globdat )  const override;

  /**
   * @brief Handle the actions GET_MATRIX0, GET_INT_VECTOR,
   *        GET_MATRIX2, INIT, ADVANCE, COMMIT, CANCEL, GET_TABLE and
   *        XActions::SET_STEP_SIZE.
   */
  virtual bool              takeAction

    ( const String&           action,
      const Properties&       params,
      const Properties&       globdat ) override;


 protected:

  virtual                  ~SaturatedPorousModel  ();


 private:

  /**
   * @brief Assemble the tangent matrix (if @p mbuilder is not null)
   *        and the internal force vector.
   */
  void                      getMatrix_

    ( Ref<MatrixBuilder>      mbuilder,
      const Vector&           force,
      const Vector&           state0,
      const Vector&           state,
      const double            time0,
      const double            time );

  /// @brief Assemble the consistent mass matrix (displacement DOFs).
  void                      getMatrix2_

    ( MatrixBuilder&          mbuilder );

  /// @brief Tie the mid-side pressure DOFs of quadratic elements.
  void                      setConstraints_

    ( Constraints&            cons );

  /// @brief Fill the `stress` and `strain` tables (nodes or elements).
  bool                      getTable_

    ( const Properties&       params,
      const Properties&       globdat );

  /**
   * @brief Add effective stresses or strains to a node or element
   *        table; the caller divides by the weights.
   */
  void                      getPostData_

    ( XTable&                 table,
      const Vector&           weights,
      const bool              wantStress,
      const bool              nodal,
      const Properties&       globdat );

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
  IdxVector                 presTypes_;    ///< Pressure DOF type (view on dofTypes_)
  IdxVector                 dispTypes_;    ///< Displacement DOF types (view on dofTypes_)

  Ref<Material>             material_;     ///< Small strain material (effective stress)

  ShapeGradsFunc            getShapeGrads_; ///< B-matrix function
  ShapeFunc                 getShapeFuncs_; ///< N-matrix function

  SparseArray <int, 2>      ipMpMap_;      ///< (element, ip) -> material point

  double                    kappa_;        ///< Intrinsic permeability
  double                    mu_;           ///< Dynamic viscosity of the fluid
  double                    Ks_;           ///< Bulk modulus of the solid grains
  double                    Kf_;           ///< Bulk modulus of the fluid
  double                    phi_;          ///< Porosity
  double                    alpha_;        ///< Biot coefficient
  double                    dtime_;        ///< Time step

  double                    Sto_;          ///< Storage coefficient
  double                    Keff_;         ///< kappa / mu
  Vector                    voigtDiv_;     ///< Voigt form of the identity (divergence)

  double                    lastTime_;     ///< Time of the last committed step
  bool                      ownTime_;      ///< This model advanced the time of the current step
};

#endif
