/*
 *  Copyright (C) 2007 TU Delft. All rights reserved.
 *
 *  This class implements the gradient enhanced damage model
 *  using finite elements. The number of elements and the
 *  integration scheme/element can be changed during the
 *  simulation.
 *
 *  Author: V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *  Date: 30 November 2007
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file GradientDamageModel.h
 *  @brief Gradient enhanced damage model.
 *
 *  Original Author: V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *  Date: 30 November 2007
 *
 *  Updates (when, what and who)
 *     - [21 February 2024] split original code into
 *     header and source files for readability, modified
 *     getMatrix_ to return only internal force when
 *     mbuilder = nullptr, added functions to obtain the
 *     strains, stresses, and damage. (RB)
 *     - [03 December 2026] Adapted to eagle: moved from materials/ to
 *     fem/solidmech/, uses the eagle Material/DamageMaterial interface
 *     and the SmallStrainContinuumModel layout (getStress_,
 *     getElemStress_, ..., getPostData_). Removed the unused element
 *     removal code and the TbFiller output. (RB)
 *     - [19 December 2026] weak form equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef GRADIENT_DAMAGE_MODEL_H
#define GRADIENT_DAMAGE_MODEL_H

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
#include "materials/research/damage/DamageMaterial.h"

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
//   class GradientDamageModel
//=======================================================================

/** @brief
 *  The GradientDamageModel class implements the gradient enhanced damage
 *  model of Peerlings et al. (1996).
 *  <a href="https://doi.org/10.1002/(SICI)1097-0207(19961015)39:19%3C3391::AID-NME7%3E3.0.CO;2-D" target="_blank">Link to Article</a>
 *
 *  The unknowns are the displacements (`ux`, `uy`, `uz`) and the
 *  nonlocal equivalent strain \f$\bar{\varepsilon}\f$ (`eqv`), which
 *  solves
 *  \f[
 *    \bar{\varepsilon} - c \, \nabla^2 \bar{\varepsilon}
 *    = \varepsilon_{eq}(\boldsymbol{\varepsilon})
 *    \quad \text{in } \Omega , \qquad
 *    \nabla\bar{\varepsilon} \cdot \boldsymbol{n} = 0
 *    \quad \text{on } \Gamma ,
 *  \f]
 *  with \f$c\f$ the `lengthScale` of the material (a length squared) and
 *  \f$\varepsilon_{eq}\f$ the local equivalent strain.
 *
 *  @par Weak form
 *  Find \f$(\boldsymbol{u}, \bar{\varepsilon})\f$ such that, for all
 *  admissible variations
 *  \f$(\delta\boldsymbol{u}, \delta\bar{\varepsilon})\f$,
 *  \f[
 *    \int_\Omega \delta\boldsymbol{\varepsilon} :
 *      \left( 1 - \omega(\kappa) \right) \mathbb{D} : \boldsymbol{\varepsilon} \, d\Omega
 *    = \int_\Omega \delta\boldsymbol{u} \cdot \boldsymbol{b} \, d\Omega
 *    + \int_{\Gamma_t} \delta\boldsymbol{u} \cdot \bar{\boldsymbol{t}} \, d\Gamma ,
 *  \f]
 *  \f[
 *    \int_\Omega \left( \delta\bar{\varepsilon} \, \bar{\varepsilon}
 *      + c \, \nabla\delta\bar{\varepsilon} \cdot \nabla\bar{\varepsilon} \right) d\Omega
 *    - \int_\Omega \delta\bar{\varepsilon} \, \varepsilon_{eq}(\boldsymbol{\varepsilon}) \, d\Omega
 *    = 0 .
 *  \f]
 *  The damage \f$\omega\f$ is driven by the largest nonlocal equivalent
 *  strain reached so far, \f$\kappa = \max_\tau \bar{\varepsilon}(\tau)\f$
 *  (see DamageMaterial). The loads come from the load models. For
 *  solvers that ask for the mass matrix, the inertia term
 *  \f$\int_\Omega \rho \, \delta\boldsymbol{u} \cdot \ddot{\boldsymbol{u}} \, d\Omega\f$
 *  is added to the first equation.
 *
 *  @par Discrete form
 *  With the displacement matrices \f$\mathbf{N}_u, \mathbf{B}_u\f$ and
 *  the shape functions \f$\mathbf{N}\f$ and gradients \f$\mathbf{B}\f$ of
 *  \f$\bar{\varepsilon}\f$, the blocks of the tangent matrix are
 *  \f[
 *    \mathbf{K}_{uu} = \int_\Omega \mathbf{B}_u^T (1 - \omega) \mathbf{D} \mathbf{B}_u \, d\Omega , \qquad
 *    \mathbf{K}_{u\bar{\varepsilon}} = - \int_\Omega \mathbf{B}_u^T \mathbf{D} \boldsymbol{\varepsilon} \,
 *      \frac{d\omega}{d\kappa} \, \mathbf{N} \, d\Omega ,
 *  \f]
 *  \f[
 *    \mathbf{K}_{\bar{\varepsilon}u} = - \int_\Omega \mathbf{N}^T
 *      \left( \frac{\partial\varepsilon_{eq}}{\partial\boldsymbol{\varepsilon}} \right)^T \mathbf{B}_u \, d\Omega , \qquad
 *    \mathbf{K}_{\bar{\varepsilon}\bar{\varepsilon}} = \int_\Omega
 *      \left( \mathbf{N}^T \mathbf{N} + c \, \mathbf{B}^T \mathbf{B} \right) d\Omega ,
 *  \f]
 *  where \f$\mathbf{K}_{u\bar{\varepsilon}}\f$ is present only in points
 *  where the damage grows.
 *
 *  The material must be of type `Damage` (DamageMaterial). The tangent
 *  matrix is not symmetric, so the matrix must be declared with
 *  `symmetric = false`.
 *
 *  For quadratic elements (Line3, Triangle6, Quad8) the eqv DOFs of the
 *  mid-side nodes are constrained, so that eqv is interpolated
 *  linearly.
 */

class GradientDamageModel : public Model
{
 public:

  typedef GradientDamageModel Self;   ///< This class
  typedef Model               Super;  ///< Base class

  static const char* DOF_NAMES[3];         ///< Displacement DOF names
  static const char* EQV_NAME;             ///< Nonlocal equivalent strain DOF name
  static const char* SHAPE_PROP;           ///< Property key for element shape
  static const char* MATERIAL_PROP;        ///< Property key for material model
  static const char* STRESS_NAMES[4][6];   ///< Voigt component names per rank

  /**
   * @brief Constructs a `GradientDamageModel` instance.
   *
   * @param[in] name    Model instance name.
   * @param[in] conf    Configuration properties written by the model.
   * @param[in] props   User-supplied input properties.
   * @param[in] globdat Global simulation database.
   */
  GradientDamageModel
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
  virtual ~GradientDamageModel();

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
   *
   * @param[out] mbuilder Matrix builder for the mass matrix.
   */
  void getMatrix2_
  ( MatrixBuilder& mbuilder );

  /**
   * @brief Constrains the mid-side eqv DOFs of quadratic elements.
   *
   * @param[in,out] cons Constraints of the DOF space.
   */
  void setConstraints_
  ( Constraints& cons );

  /**
   * @brief Populates post-processing tables requested via `params`.
   *
   * Supported tables: `stress`, `strain` and `damage`, on either
   * nodes (smoothed) or elements (integration-point average).
   *
   * @param[in,out] params  Properties containing the target table and options.
   * @param[in]     globdat Global simulation database.
   *
   * @return `true` if a table was populated, `false` otherwise.
   */
  bool getTable_
  ( const Properties& params,
    const Properties& globdat );

  /// Data written by getPostData_
  enum PostData
  {
    STRESS,   ///< Cauchy stress
    STRAIN,   ///< small strain
    DAMAGE    ///< damage omega
  };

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
   * @brief Computes nodal damage (shape-function weighted average).
   */
  void getDamage_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /**
   * @brief Computes element-averaged damage (mean over integration points).
   */
  void getElemDamage_
  ( XTable&           table,
    const Vector&     weights,
    const Properties& globdat );

  /**
   * @brief Shared implementation of the six table functions above.
   *
   * Values are added to `table` and the corresponding row weights
   * are added to `weights`; the caller divides by the weights.
   * The material history is not changed.
   *
   * @param[out] table    Output table (node or element rows).
   * @param[in]  weights  Row weights; the weights of the rows written
   *                      are incremented.
   * @param[in]  what     Quantity to write.
   * @param[in]  nodal    `true` for node rows, `false` for element rows.
   * @param[in]  globdat  Global simulation database.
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

 private:

  Assignable<ElemGroup>    egroup_;        ///< Element group assigned to this model
  Assignable<ElemSet>      elems_;         ///< Element set corresponding to `egroup_`
  Assignable<NodeSet>      nodes_;         ///< Unique node set corresponding to `elems_`

  int                      rank_;          ///< Spatial dimension / mesh rank

  Ref<IShape>              shape_;         ///< Interpolation shape function
  Ref<XDofSpace>           dofs_;          ///< Degree-of-freedom space
  IdxVector                dofTypes_;      ///< Displacement types, then eqv
  IdxVector                dispTypes_;     ///< Displacement DOF types (view of dofTypes_)
  IdxVector                eqvTypes_;      ///< eqv DOF type (view of dofTypes_)

  Ref<DamageMaterial>      material_;      ///< Damage material at the integration points

  ShapeGradsFunc           getShapeGrads_; ///< Rank-dependent shape-gradient (B-matrix) helper
  ShapeFunc                getShapeFuncs_; ///< Rank-dependent shape-function (N-matrix) helper

  SparseArray<int, 2>      ipMpMap_;       ///< Mapping from integration points to material points
};

#endif
