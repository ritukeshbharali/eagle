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
 *  material, stress = (1 - omega) D : strain, with D the elastic
 *  (Hooke) stiffness. It is a SMALL_STRAIN material.
 *
 *  The damage omega is a function of the history variable kappa, the
 *  largest equivalent strain reached so far. Two uses are supported:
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
 *  Equivalent strain (`eqvStrain`): `Mazars`, `vonMises` (needs `eta`,
 *  the compressive/tensile strength ratio) or `Energy` (0.5 eps.D.eps).
 *  In 2D plane stress the out-of-plane strain
 *  eps_zz = -nu/(1-nu) (eps_xx + eps_yy) is included; in 1D the lateral
 *  strains are -nu eps_xx.
 *
 *  Softening law (`softening`) and its parameters:
 *
 *  | softening      | parameters             | omega(kappa) for kappa >= kappaI |
 *  |----------------|------------------------|----------------------------------|
 *  | `perfect`      |                        | 1 - kI/k                         |
 *  | `linear1`      | kappaC                 | kC (k-kI) / (k (kC-kI))          |
 *  | `linear2`      | kappaC                 | (k-kI) / (kC-kI)                 |
 *  | `exponential1` | alpha, beta            | 1 - kI/k (1 - alpha + alpha exp(-beta (k-kI))) |
 *  | `exponential2` | kappaC                 | 1 - kI/k exp(-(k-kI)/(kC-kI))    |
 *  | `power`        | kappaC, alpha, beta    | 1 - (kI/k)^beta ((kC-k)/(kC-kI))^alpha |
 *  | `hyperbolic`   | b                      | 1 - 1/(1 + b (k-kI))             |
 *  | `expoEnergy`   | kappaC, s              | 1 - exp(-((k-kI)/kC)^s)          |
 *  | `polynomial`   | kappaC                 | 1 - kI/k (1 - 3a^2 + 2a^3), a = (k-kI)/(kC-kI) |
 *  | `multilinear`  | kappaP, kappaC         | stress plateau at ft up to kP, then linear to zero at kC |
 *
 *  The damage threshold is given by `kappaI` or by the tensile strength
 *  `ft` (kappaI = ft / young). Laws that reach omega = 1 are capped at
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

  typedef DamageMaterial Self;
  typedef Material       Super;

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
