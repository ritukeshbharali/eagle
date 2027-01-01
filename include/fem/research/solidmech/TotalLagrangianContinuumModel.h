/**
 * @file TotalLagrangianContinuumModel.h
 * @brief Large strain continuum finite element model (total Lagrangian).
 *
 * @author R. Bharali (ritukesh.bharali@chalmers.se)
 * @date 03 December 2026
 *
 * All quantities refer to the undeformed (reference) configuration:
 *
 *   F  = I + du/dX                       deformation gradient
 *   E  = 1/2 (F^T F - I)                 Green-Lagrange strain
 *   S  = S(E), D = dS/dE                 from a LARGE_STRAIN material
 *
 *   f_int = sum_ip  w  B_L^T S
 *   K     = sum_ip  w  ( B_L^T D B_L + K_geo )
 *
 * where B_L(F) is the nonlinear strain-displacement matrix (dE = B_L du)
 * and K_geo the geometric (initial stress) stiffness, built from S.
 *
 * Usage:
 *
 *   bulk = "TotalLagrangianContinuum"
 *   {
 *     elements = "DomainElems";
 *     shape    = { type = "Triangle3"; intScheme = "Gauss1"; };
 *     material = { type = "NeoHooke"; lambda = 4.8e3; mu = 8.5e3; };
 *   };
 *
 * Post-processing tables (on nodes or elements):
 *   - `stress` : Cauchy stress sigma = F S F^T / J
 *   - `pk2`    : 2nd Piola-Kirchhoff stress S
 *   - `strain` : Green-Lagrange strain E (engineering shear)
 *
 *  Updates (when, what and who)
 *     - [03 December 2026] rewritten in the format of
 *       SmallStrainContinuumModel, with getStress_,
 *       getElemStress_, getPK2Stress_, getElemPK2Stress_,
 *       getStrain_ and getElemStrain_. (RB)
 *     - [19 December 2026] weak form equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef TOTAL_LAGRANGIAN_CONTINUUM_MODEL_H
#define TOTAL_LAGRANGIAN_CONTINUUM_MODEL_H

/* Include jem and jive headers */
#include <jem/base/Array.h>
#include <jem/base/System.h>
#include <jem/numeric/algebra/matmul.h>
#include <jem/numeric/algebra/MatmulChain.h>
#include <jem/util/Properties.h>
#include <jem/util/SparseArray.h>
#include <jive/util/utilities.h>
#include <jive/util/XTable.h>
#include <jive/util/XDofSpace.h>
#include <jive/util/Assignable.h>
#include <jive/algebra/MatrixBuilder.h>
#include <jive/model/Model.h>
#include <jive/model/ModelFactory.h>
#include <jive/model/StateVector.h>
#include <jive/geom/InternalShape.h>
#include <jive/geom/IShapeFactory.h>
#include <jive/fem/ElementGroup.h>
#include <jive/util/Globdat.h>

/* Include falcon headers */
#include "util/ShapeUtils.h"
#include "materials/research/Material.h"

using namespace jem;

using jem::numeric::matmul;
using jem::numeric::MatmulChain;
using jem::util::SparseArray;
using jem::util::Properties;
using jive::Vector;
using jive::IdxVector;
using jive::Matrix;
using jive::Cubix;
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
//   class TotalLagrangianContinuumModel
//=======================================================================

/**
 * @brief Total Lagrangian continuum finite element model.
 *
 * Implements a continuum FE model for large strain analyses. Accepts
 * only LARGE_STRAIN materials (NeoHooke, StVenantKirchhoff), and 2D (plane strain or
 * axisymmetric) or 3D meshes.
 *
 * @par Weak form
 * In the reference configuration \f$\Omega_0\f$, find the displacement
 * \f$\boldsymbol{u}\f$ such that, for all admissible variations
 * \f$\delta\boldsymbol{u}\f$,
 * \f[
 *   \int_{\Omega_0} \rho_0 \, \delta\boldsymbol{u} \cdot \ddot{\boldsymbol{u}} \, d\Omega_0
 *   + \int_{\Omega_0} \delta\boldsymbol{E} : \boldsymbol{S}(\boldsymbol{E}) \, d\Omega_0
 *   = \int_{\Omega_0} \delta\boldsymbol{u} \cdot \boldsymbol{b}_0 \, d\Omega_0
 *   + \int_{\Gamma_{t0}} \delta\boldsymbol{u} \cdot \bar{\boldsymbol{t}}_0 \, d\Gamma_0 ,
 * \f]
 * with the deformation gradient, the Green-Lagrange strain and its
 * variation
 * \f[
 *   \boldsymbol{F} = \boldsymbol{I} + \frac{\partial\boldsymbol{u}}{\partial\boldsymbol{X}} , \qquad
 *   \boldsymbol{E} = \tfrac{1}{2} \left( \boldsymbol{F}^T \boldsymbol{F} - \boldsymbol{I} \right) , \qquad
 *   \delta\boldsymbol{E} = \tfrac{1}{2} \left( \delta\boldsymbol{F}^T \boldsymbol{F}
 *                        + \boldsymbol{F}^T \delta\boldsymbol{F} \right) ,
 * \f]
 * and \f$\boldsymbol{S}\f$ the 2nd Piola-Kirchhoff stress. This model
 * assembles the left-hand side. The loads come from the load models;
 * the inertia term is used only by solvers that ask for the mass
 * matrix.
 *
 * @par Discrete form
 * With \f$\delta\boldsymbol{E} = \mathbf{B}_L(\boldsymbol{F}) \, \delta\mathbf{a}\f$
 * and \f$\mathbf{D} = \partial\boldsymbol{S} / \partial\boldsymbol{E}\f$:
 * \f[
 *   \mathbf{f}_{int} = \int_{\Omega_0} \mathbf{B}_L^T \boldsymbol{S} \, d\Omega_0 , \qquad
 *   \mathbf{K} = \int_{\Omega_0} \mathbf{B}_L^T \mathbf{D} \mathbf{B}_L \, d\Omega_0 + \mathbf{K}_{geo} ,
 * \f]
 * \f[
 *   \mathbf{K}_{geo}^{ab} = \boldsymbol{I} \int_{\Omega_0}
 *     \nabla_0 N_a \cdot \boldsymbol{S} \, \nabla_0 N_b \, d\Omega_0 , \qquad
 *   \mathbf{M} = \int_{\Omega_0} \rho_0 \, \mathbf{N}^T \mathbf{N} \, d\Omega_0 ,
 * \f]
 * for the nodes \f$a\f$ and \f$b\f$. The Cauchy stress of the output is
 * \f$\boldsymbol{\sigma} = J^{-1} \boldsymbol{F} \boldsymbol{S} \boldsymbol{F}^T\f$,
 * with \f$J = \det\boldsymbol{F}\f$.
 *
 * @par Axisymmetry
 * Axisymmetric analysis is selected with `state = "AXISYMMETRIC"` in
 * the material. Then x is the axial coordinate and y the radius R (in
 * the reference configuration). The hoop stretch
 * \f$F_{\theta\theta} = 1 + u_r / R\f$ gives the hoop strain
 * \f$E_{\theta\theta} = \tfrac{1}{2} (F_{\theta\theta}^2 - 1)\f$ in Voigt
 * slot 2 ("zz"), \f$\mathbf{B}_L\f$ gets the row
 * \f$F_{\theta\theta} N_a / R\f$, the geometric stiffness gets the term
 * \f$S_{\theta\theta} N_a N_b / R^2\f$, and every integration weight is
 * multiplied by \f$2 \pi R\f$, so forces and reactions refer to the full
 * ring. The mesh must lie in y >= 0.
 */
class TotalLagrangianContinuumModel : public Model
{
 public:

  typedef TotalLagrangianContinuumModel Self;   ///< This class
  typedef Model                         Super;  ///< Base class

  static const char* TYPE_NAME;            ///< Model type name ("TotalLagrangianContinuum")
  static const char* DOF_NAMES[3];         ///< Displacement degree-of-freedom names
  static const char* SHAPE_PROP;           ///< Property key for element shape
  static const char* MATERIAL_PROP;        ///< Property key for material model
  static const char* STRESS_NAMES[4][6];   ///< Voigt component names per rank

  /**
   * @brief Constructs a `TotalLagrangianContinuumModel` instance.
   *
   * @param[in] name    Model instance name.
   * @param[in] conf    Configuration properties written by the model.
   * @param[in] props   User-supplied input properties.
   * @param[in] globdat Global simulation database.
   */
  TotalLagrangianContinuumModel
  ( const String&     name,
    const Properties& conf,
    const Properties& props,
    const Properties& globdat );

  /**
   * @brief Configures model parameters from input properties.
   *
   * @param[in] props   User-supplied input properties.
   * @param[in] globdat Global simulation database.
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
  virtual ~TotalLagrangianContinuumModel();

 private:

  /**
   * @brief Quantity written by getPostData_.
   */
  enum PostData
  {
    CAUCHY_STRESS,   ///< Cauchy stress sigma = F S F^T / J
    PK2_STRESS,      ///< 2nd Piola-Kirchhoff stress S
    GL_STRAIN        ///< Green-Lagrange strain E
  };

  /**
   * @brief Assembles the tangent stiffness matrix and internal force vector.
   *
   * @param[out] mbuilder Matrix builder for the stiffness matrix
   *                      (`nullptr`: internal force only).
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
   * @brief Assembles the mass matrix (reference density).
   *
   * @param[out] mbuilder Matrix builder for the mass matrix.
   */
  void getMatrix2_
  ( MatrixBuilder& mbuilder );

  /**
   * @brief Populates post-processing tables requested via `params`.
   *
   * Supported tables: `stress`, `pk2` and `strain`, on either nodes
   * (smoothed) or elements (integration-point average).
   *
   * @param[in,out] params  Properties containing the target table and options.
   * @param[in]     globdat Global simulation database.
   *
   * @return `true` if a table was populated, `false` otherwise.
   */
  bool getTable_
  ( const Properties& params,
    const Properties& globdat );

  /**
   * @brief Computes nodal Cauchy stresses (shape-function weighted average).
   */
  void getStress_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /**
   * @brief Computes element-averaged Cauchy stresses.
   */
  void getElemStress_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /**
   * @brief Computes nodal 2nd Piola-Kirchhoff stresses.
   */
  void getPK2Stress_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /**
   * @brief Computes element-averaged 2nd Piola-Kirchhoff stresses.
   */
  void getElemPK2Stress_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /**
   * @brief Computes nodal Green-Lagrange strains.
   */
  void getStrain_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /**
   * @brief Computes element-averaged Green-Lagrange strains.
   */
  void getElemStrain_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /**
   * @brief Shared implementation of the six table functions above.
   *
   * Values are added to `table` and the corresponding row weights
   * are added to `weights`; the caller divides by the weights.
   *
   * @param[out] table   Output table (node or element rows).
   * @param[in]  weights Row weights; the weights of the rows written
   *                     are incremented.
   * @param[in]  what    Quantity to compute.
   * @param[in]  nodal   `true` for node rows, `false` for element rows.
   * @param[in]  globdat Global simulation database.
   */
  void getPostData_
  ( XTable&           table,
    const Vector&     weights,
    const PostData    what,
    const bool        nodal,
    const Properties& globdat );

  /**
   * @brief Writes internal material variables to a table (no-op for
   *        hyperelastic models).
   *
   * @param[out] table   Output table for internal variables.
   * @param[in]  weights Weighting vector for table assembly.
   */
  void getIntVars_
  ( XTable&       table,
    const Vector& weights );

  /**
   * @brief Checks or commits step state (no-op for hyperelastic models).
   *
   * @param[in,out] params Step commit parameters.
   */
  void checkCommit_
  ( const Properties& params );

  /**
   * @brief Initializes the mapping between integration points and material points.
   */
  void initializeIPMPMap_();

 private:

  Assignable<ElemGroup>    egroup_;        ///< Element group assigned to this model
  Assignable<ElemSet>      elems_;         ///< Element set corresponding to `egroup_`
  Assignable<NodeSet>      nodes_;         ///< Unique node set corresponding to `elems_`

  int                      rank_;          ///< Spatial dimension / mesh rank
  bool                     axisym_;        ///< Axisymmetric (material state AXISYMMETRIC, 2D)

  Ref<IShape>              shape_;         ///< Interpolation shape function
  Ref<XDofSpace>           dofs_;          ///< Degree-of-freedom space
  IdxVector                dofTypes_;      ///< Indices of registered DoF types

  Ref<Material>            material_;      ///< Large strain material evaluated at integration points

  BMatrixLinFunc           getBMatrixLin_; ///< Rank-dependent nonlinear B-matrix B_L(F) helper
  ShapeFunc                getShapeFuncs_; ///< Rank-dependent shape-function (N-matrix) helper

  SparseArray<int, 2>      ipMpMap_;       ///< Mapping from integration points to material points
};

#endif
