/**
 * @file SmallStrainContinuumModel.h
 * @brief Small strain continuum finite element model.
 *
 * @author R. Bharali (ritukesh.bharali@chalmers.se)
 * @date 02 March 2022
 *
 * @par Changelog
 * - **25 March 2022 (RB):** Added support for integration-point-averaged element
 *   output via `getElemStress_` and `getElemStrain_`.
 *
 *  Updates (when, what and who)
 *     - [25 March 2022] added option for integration
 *       point averaged element data. getElemStress_
 *       and getElemStrain_ are the new functions.
 *       (RB)
 *     - [19 December 2026] weak form equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef SMALL_STRAIN_CONTINUUM_MODEL_H
#define SMALL_STRAIN_CONTINUUM_MODEL_H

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
using jive::IntMatrix;
using jive::Matrix;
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
//   class SmallStrainContinuumModel
//=======================================================================

/**
 * @brief Small strain continuum finite element model.
 *
 * Implements a continuum FE model for small-strain analyses using linear
 * elastic, plastic, and damage material models.
 *
 * @par Weak form
 * Find the displacement \f$\boldsymbol{u}\f$ such that, for all
 * admissible variations \f$\delta\boldsymbol{u}\f$,
 * \f[
 *   \int_\Omega \rho \, \delta\boldsymbol{u} \cdot \ddot{\boldsymbol{u}} \, d\Omega
 *   + \int_\Omega \delta\boldsymbol{\varepsilon} : \boldsymbol{\sigma}(\boldsymbol{\varepsilon}) \, d\Omega
 *   = \int_\Omega \delta\boldsymbol{u} \cdot \boldsymbol{b} \, d\Omega
 *   + \int_{\Gamma_t} \delta\boldsymbol{u} \cdot \bar{\boldsymbol{t}} \, d\Gamma ,
 *   \qquad
 *   \boldsymbol{\varepsilon} = \tfrac{1}{2} \left( \nabla\boldsymbol{u} + \nabla\boldsymbol{u}^T \right) .
 * \f]
 * This model assembles the left-hand side. The body forces
 * \f$\boldsymbol{b}\f$ and the tractions \f$\bar{\boldsymbol{t}}\f$ come
 * from the load models; the inertia term is used only by solvers that
 * ask for the mass matrix.
 *
 * @par Discrete form
 * With \f$\boldsymbol{u} = \mathbf{N} \mathbf{a}\f$,
 * \f$\boldsymbol{\varepsilon} = \mathbf{B} \mathbf{a}\f$ and the material
 * tangent \f$\mathbf{D} = \partial\boldsymbol{\sigma} / \partial\boldsymbol{\varepsilon}\f$:
 * \f[
 *   \mathbf{f}_{int} = \int_\Omega \mathbf{B}^T \boldsymbol{\sigma} \, d\Omega , \qquad
 *   \mathbf{K} = \int_\Omega \mathbf{B}^T \mathbf{D} \mathbf{B} \, d\Omega , \qquad
 *   \mathbf{M} = \int_\Omega \rho \, \mathbf{N}^T \mathbf{N} \, d\Omega .
 * \f]
 *
 * @par Axisymmetry
 * Axisymmetric analysis (2D) is selected with `state = "AXISYMMETRIC"`
 * in the material. Then x is the axial coordinate and y the radius,
 * the strain gets the hoop component
 * \f$\varepsilon_{\theta\theta} = u_r / r\f$ in Voigt slot 2 ("zz"), and
 * every integration weight is multiplied by \f$2 \pi r\f$, so
 * forces and reactions refer to the full ring. The mesh must lie in
 * y >= 0.
 */
class SmallStrainContinuumModel : public Model
{
 public:

  typedef SmallStrainContinuumModel Self;   ///< This class
  typedef Model                     Super;  ///< Base class

  static const char* DOF_NAMES[3];         ///< Displacement degree-of-freedom names
  static const char* SHAPE_PROP;           ///< Property key for element shape
  static const char* MATERIAL_PROP;        ///< Property key for material model
  static const char* STRESS_NAMES[4][6];   ///< Voigt component names per rank

  /**
   * @brief Constructs a `SmallStrainContinuumModel` instance.
   *
   * @param[in] name    Model instance name.
   * @param[in] conf    Configuration properties written by the model.
   * @param[in] props   User-supplied input properties.
   * @param[in] globdat Global simulation database.
   */
  SmallStrainContinuumModel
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
  virtual ~SmallStrainContinuumModel();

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
   * @brief Assembles the damping matrix.
   *
   * @param[out] mbuilder Matrix builder for the damping matrix.
   */
  void getMatrix1_
  ( MatrixBuilder& mbuilder );

  /**
   * @brief Assembles the mass matrix.
   *
   * @param[out] mbuilder Matrix builder for the mass matrix.
   */
  void getMatrix2_
  ( MatrixBuilder& mbuilder );

  /**
   * @brief Populates post-processing tables requested via `params`.
   *
   * Supported tables: `stress` and `strain`, on either nodes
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
   * @brief Shared implementation of the four table functions above.
   *
   * Values are added to `table` and the corresponding row weights
   * are added to `weights`; the caller divides by the weights.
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

  ShapeGradsFunc           getShapeGrads_; ///< Rank-dependent shape-gradient (B-matrix) helper
  ShapeFunc                getShapeFuncs_; ///< Rank-dependent shape-function (N-matrix) helper

  SparseArray<int, 2>      ipMpMap_;       ///< Mapping from integration points to material points
};

#endif