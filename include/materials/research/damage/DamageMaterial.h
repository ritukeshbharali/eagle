/*
 *  Copyright (C) 2007 TU Delft. All rights reserved.
 *
 *  This class implemens the isotropic elastic-damage material
 *  This represents the material at a point in space.
 *  It is implemented in such a way that can be used for any
 *  discretisation methods, say finite elements, EFG and so on.
 *
 *  Author: V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *  Date: 30 November 2007
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file DamageMaterial.h
 *  @brief Isotropic damage material model.
 *
 *  Original Author: V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *  Date: 30 November 2007
 *
 *  Updates (when, what and who)
 *     - [21 February 2024] Integrated old damage laws,
 *     linear1, linear2, and new polynomial and multilinear.
 *     Removed Rankine type equivalent strain measure. (RB)
 *     - [03 December 2026] Ported from falcon to the eagle Material
 *     interface. Equivalent strain derivatives rewritten for the
 *     eagle Voigt convention, softening law fixes, commit() copies
 *     instead of swapping the history. The mesh-adjusted (element
 *     size `he`) variants were not ported. (RB)
 *     - [19 December 2026] material law equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef DAMAGE_MATERIAL_H
#define DAMAGE_MATERIAL_H

#include <jive/Array.h>

#include "materials/research/elasticity/HookeMaterial.h"
#include "materials/research/Material.h"
#include "materials/research/damage/VonMisesStrain.h"

// =======================================================================
//  class DamageMaterial
// =======================================================================

/** @brief
 *  The DamageMaterial class implements an isotropic elastic-damage
 *  material. It is a SMALL_STRAIN material.
 *
 *  @par Material law
 *  \f[
 *    \boldsymbol{\sigma} = \left( 1 - \omega(\kappa) \right)
 *      \mathbb{D} : \boldsymbol{\varepsilon} , \qquad
 *    \kappa(t) = \max_{\tau \le t} \varepsilon_{eq}(\tau) ,
 *  \f]
 *  with \f$\mathbb{D}\f$ the elastic (Hooke) stiffness. The damage
 *  \f$\omega\f$ is a function of the history variable \f$\kappa\f$, the
 *  largest equivalent strain reached so far; \f$\omega = 0\f$ for
 *  \f$\kappa < \kappa_I\f$. The consistent tangent is
 *  \f[
 *    \frac{\partial\boldsymbol{\sigma}}{\partial\boldsymbol{\varepsilon}}
 *    = (1 - \omega) \, \mathbb{D} - \frac{d\omega}{d\kappa} \,
 *      (\mathbb{D} : \boldsymbol{\varepsilon}) \otimes
 *      \frac{\partial\varepsilon_{eq}}{\partial\boldsymbol{\varepsilon}} ,
 *  \f]
 *  where the second term is present only when the damage grows.
 *
 *  Two uses are supported:
 *
 *  - **local damage**: update() computes the equivalent strain from the
 *    strain and returns the consistent tangent. Usable with
 *    SmallStrainContinuum, but the results are mesh-dependent once the
 *    material softens.
 *  - **nonlocal (gradient) damage**: updateNonlocal() takes the
 *    equivalent strain from the finite element model (the nonlocal
 *    equivalent strain of GradientDamageModel) and returns the secant
 *    stiffness; the model adds the remaining tangent terms.
 *
 *  @par Equivalent strain
 *  Selected with `eqvStrain`: `Mazars`, `vonMises` (needs `eta`, the
 *  compressive/tensile strength ratio, see VonMisesStrain) or `Energy`:
 *  \f[
 *    \varepsilon_{eq} = \sqrt{ \sum_{a=1}^{3} \langle\varepsilon_a\rangle_+^2 }
 *      \;\; \text{(Mazars)} , \qquad
 *    \varepsilon_{eq} = \tfrac{1}{2} \, \boldsymbol{\varepsilon} : \mathbb{D} : \boldsymbol{\varepsilon}
 *      \;\; \text{(Energy)} ,
 *  \f]
 *  with \f$\varepsilon_a\f$ the principal strains and
 *  \f$\langle x\rangle_+ = \max(x, 0)\f$. In 2D plane stress the
 *  out-of-plane strain
 *  \f$\varepsilon_{zz} = -\frac{\nu}{1 - \nu} (\varepsilon_{xx} + \varepsilon_{yy})\f$
 *  is included; in 1D the lateral strains are
 *  \f$-\nu \, \varepsilon_{xx}\f$.
 *
 *  @par Softening law
 *  Selected with `softening`; \f$\omega(\kappa)\f$ for
 *  \f$\kappa \ge \kappa_I\f$:
 *
 *  | softening      | parameters             | \f$\omega(\kappa)\f$ |
 *  |----------------|------------------------|----------------------------------|
 *  | `perfect`      |                        | \f$1 - \frac{\kappa_I}{\kappa}\f$ |
 *  | `linear1`      | kappaC                 | \f$\frac{\kappa_C (\kappa - \kappa_I)}{\kappa (\kappa_C - \kappa_I)}\f$ |
 *  | `linear2`      | kappaC                 | \f$\frac{\kappa - \kappa_I}{\kappa_C - \kappa_I}\f$ |
 *  | `exponential1` | alpha, beta            | \f$1 - \frac{\kappa_I}{\kappa} \left( 1 - \alpha + \alpha \, e^{-\beta (\kappa - \kappa_I)} \right)\f$ |
 *  | `exponential2` | kappaC                 | \f$1 - \frac{\kappa_I}{\kappa} \exp\left( -\frac{\kappa - \kappa_I}{\kappa_C - \kappa_I} \right)\f$ |
 *  | `power`        | kappaC, alpha, beta    | \f$1 - \left( \frac{\kappa_I}{\kappa} \right)^\beta \left( \frac{\kappa_C - \kappa}{\kappa_C - \kappa_I} \right)^\alpha\f$ |
 *  | `hyperbolic`   | b                      | \f$1 - \frac{1}{1 + b (\kappa - \kappa_I)}\f$ |
 *  | `expoEnergy`   | kappaC, s              | \f$1 - \exp\left( -\left( \frac{\kappa - \kappa_I}{\kappa_C} \right)^s \right)\f$ |
 *  | `polynomial`   | kappaC                 | \f$1 - \frac{\kappa_I}{\kappa} \left( 1 - 3 a^2 + 2 a^3 \right), \; a = \frac{\kappa - \kappa_I}{\kappa_C - \kappa_I}\f$ |
 *  | `multilinear`  | kappaP, kappaC         | \f$1 - \frac{\kappa_I}{\kappa}\f$ for \f$\kappa \le \kappa_P\f$ (plateau at \f$f_t\f$), then \f$1 - \frac{\kappa_I}{\kappa} \frac{\kappa_C - \kappa}{\kappa_C - \kappa_P}\f$ |
 *
 *  The damage threshold is given by `kappaI` or by the tensile strength
 *  `ft` (\f$\kappa_I = f_t / E\f$). Laws that reach \f$\omega = 1\f$
 *  (at \f$\kappa_C\f$) are capped at
 *  CRITICAL_DAMAGE. The elastic properties (`young`, `poisson`, `state`,
 *  `rho`, `area`) are those of HookeMaterial. `lengthScale` is the
 *  gradient parameter c (a length squared) used by GradientDamageModel.
 *
 *  Original Author: Vinh Phu Nguyen (Aug, 2007, TU Delft)
 *  See ofeFRAC (https://github.com/vinhphunguyen/ofeFRAC)
 */

class DamageMaterial : public Material
{
 public:

  typedef DamageMaterial Self;   ///< This class
  typedef Material       Super;  ///< Base class

  /// Softening law
  enum SofteningLaw
  {
    Perfect,
    Linear1,
    Linear2,
    Exponential1,
    Exponential2,
    Power,
    Hyperbolic,
    ExpoEnergy,
    Polynomial,
    Multilinear
  };

  /// Equivalent strain definition
  enum EquiStrainDef
  {
    Mazars,
    VonMises,
    StrainEnergy
  };

  static const char*  SOFTENING_PROP;   ///< "softening": softening law
  static const char*  EQUISTRAIN_PROP;  ///< "eqvStrain": equivalent strain definition
  static const char*  KAPPAI_PROP;      ///< "kappaI": damage initiation threshold
  static const char*  KAPPAP_PROP;      ///< "kappaP": end of plateau (multilinear)
  static const char*  KAPPAC_PROP;      ///< "kappaC": softening parameter
  static const char*  TENSILE_PROP;     ///< "ft": tensile strength; kappaI = ft / E if kappaI is not given
  static const char*  ALPHA_PROP;       ///< "alpha": exponential/power parameter
  static const char*  BETA_PROP;        ///< "beta": exponential/power parameter
  static const char*  ETA_PROP;         ///< "eta": ratio fc / ft (von Mises)
  static const char*  B_PROP;           ///< "b": hyperbolic parameter
  static const char*  S_PROP;           ///< "s": ExpoEnergy parameter
  static const char*  LENGTH_PROP;      ///< "lengthScale": gradient parameter c (length^2)

  /// Damage value used in place of 1 (keeps the stiffness non-singular)
  static const double CRITICAL_DAMAGE;

  /**
   * @brief Constructor; creates the elastic part (HookeMaterial) and
   *        sets default parameters.
   *
   * @param rank     Spatial dimension
   * @param globdat  Global data container
   */
  explicit DamageMaterial

    (const idx_t rank, const Properties& globdat);

  virtual void configure

    (const Properties& props, const Properties& globdat) override;

  virtual void getConfig

    (const Properties& conf, const Properties& globdat) const override;

  virtual void updateConfig() override;

  /**
   * @brief Local damage update.
   *
   * The equivalent strain is computed from `strain`, and `stiff` is
   * the consistent tangent (including the damage growth term).
   */
  virtual void update

    (Vector&       stress,
     Matrix&       stiff,
     const Vector& strain0,
     const Vector& strain,
     const double& time0,
     const double& time,
     const double& temp0,
     const double& temp,
     const idx_t   ipoint) override;

  /**
   * @brief Nonlocal damage update.
   *
   * @param stress     Cauchy stress (output)
   * @param stiff      Secant stiffness (1 - omega) D (output)
   * @param strain     Small strain
   * @param eqvStrain  Nonlocal equivalent strain, which drives kappa
   * @param ipoint     Material point index
   */
  void updateNonlocal

    (Vector&       stress,
     Matrix&       stiff,
     const Vector& strain,
     const double  eqvStrain,
     const idx_t   ipoint);

  virtual void allocPoints

    (const idx_t npoints) override;

  virtual idx_t pointCount() const override;

  /// Accept the current history (end of a converged step).
  virtual void commit() override;

  /// Return to the history of the last converged step.
  virtual void cancel() override;

  /// `true` if damage grows at the point in the current iteration.
  virtual bool isLoading

    (const idx_t ipoint) const override;

  /// `true` if damage grew at the point in the last converged step.
  virtual bool wasLoading

    (const idx_t ipoint) const override;

  virtual Ref<Material> clone() const override;

  // ----------------------------------------------------------
  //  getters
  // ----------------------------------------------------------

  /// History variable kappa (current iteration).
  double giveHistory

    (const idx_t ipoint) const;

  /// Damage omega (current iteration).
  double giveOmega

    (const idx_t ipoint) const;

  /// Damage omega at all points (current iteration).
  Vector giveOmega() const;

  /// Gradient parameter c (property `lengthScale`).
  double giveLengthScale() const
  {
    return c_;
  }

  /// Elastic stiffness matrix D.
  Matrix giveElasticMatrix() const;

  /// Equivalent strain for a (Voigt) strain vector.
  double getEquiStrain

    (const Vector& strain) const;

  /// Derivative of the equivalent strain with respect to the strain.
  Vector getdEpsBardEps

    (const Vector& strain) const;

  /// Damage omega as a function of kappa.
  double damageEvolution

    (const double kappa) const;

  /// Derivative d omega / d kappa.
  double getdOmegadKappa

    (const double kappa) const;

 protected:

  virtual ~DamageMaterial();

 private:

  /// Update kappa and the loading flag for an equivalent strain.
  double updateHistory_

    (const double eqvStrain,
     const idx_t  ipoint);

  /// Equivalent strain and its derivative for a 3D strain vector.
  double equiStrain3D_

    (const Vector& e6,
     Vector*       deq) const;

  /// Input name of a softening law (for getConfig()).
  static const char* softeningName_

    (const SofteningLaw law);

  /// Input name of an equivalent strain definition (for getConfig()).
  static const char* equiStrainName_

    (const EquiStrainDef def);

 private:

  SofteningLaw        softening_;    ///< Softening law
  EquiStrainDef       equiStrain_;   ///< Equivalent strain

  double              kappaI_;       ///< Damage initiation threshold
  double              kappaP_;       ///< End of plateau (multilinear)
  double              kappaC_;       ///< Softening parameter
  double              alpha_;        ///< Exponential/power parameter
  double              beta_;         ///< Exponential/power parameter
  double              b_;            ///< Hyperbolic parameter
  double              s_;            ///< ExpoEnergy parameter
  double              eta_;          ///< Ratio fc/ft (von Mises)
  double              c_;            ///< Gradient parameter (length^2)

  Vector              kappa0_;       ///< kappa, last converged step
  Vector              kappa_;        ///< kappa, current iteration
  BoolVector          loading0_;     ///< loading, last converged step
  BoolVector          loading_;      ///< loading, current iteration

  Ref<HookeMaterial>  elasticMat_;   ///< Elastic part
  Matrix              elasticMod_;   ///< Elastic stiffness D

  /// Maps the strain vector to a 3D strain vector (6 x strainCount)
  Matrix              toFull_;

  VonMisesStrain      vonMisesEqv_;  ///< Von Mises equivalent strain (eta, nu)
};

#endif
