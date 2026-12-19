/** @file TDepMaterial.h
 *  @brief Base class for temperature-dependent materials (ANSYS style).
 *
 *  TDepMaterial adds to Material what the temperature-dependent
 *  materials of ANSYS Mechanical APDL share:
 *
 *  | ANSYS                     | eagle property  | meaning                                  |
 *  |---------------------------|-----------------|------------------------------------------|
 *  | `MPTEMP`                  | `temps`         | shared table temperatures                |
 *  | `TREF` / `MP,REFT`        | `tref`          | strain-free reference temperature        |
 *  | `MP,DENS`                 | `rho`           | density rho(T)                           |
 *  | `MP,ALPX` (secant)        | `alpha`         | thermal expansion, see below             |
 *  | `MP,CTEX` (instantaneous) | `alpha` + `alphaType = "instantaneous"` |                |
 *  | `MP,THSX` (thermal strain)| `alpha` + `alphaType = "strain"` |                         |
 *  | `MPAMOD` definition temp. | `alphaDefTemp`  | temperature the secant `alpha` refers to |
 *
 *  Every property can be a constant or a table (see TempTable):
 *  linear interpolation between the table temperatures and a constant
 *  value outside the range, as ANSYS does for `MP`.
 *
 *  Thermal strain (isotropic), with T the current and Tr = `tref` the
 *  reference temperature:
 *
 *  | alphaType               | eps_th(T)                                           |
 *  |-------------------------|-----------------------------------------------------|
 *  | `secant` (default)      | alpha(T) (T - Td) - alpha(Tr) (Tr - Td),  Td = `alphaDefTemp` (default Tr) |
 *  | `instantaneous`         | integral of alpha(t) dt from Tr to T                |
 *  | `strain`                | alpha(T) - alpha(Tr)                                |
 *
 *  For Td = Tr the secant form is the usual alpha(T) (T - Tr). For
 *  Td != Tr it is the ANSYS `MPAMOD` conversion of secant data measured
 *  from Td to the reference temperature Tr.
 *
 *  How the thermal strain enters the stress depends on the kinematics:
 *
 *  - SMALL_STRAIN: additive split. The derived class receives the
 *    mechanical strain eps - eps_th; the tangent is unchanged.
 *  - LARGE_STRAIN: multiplicative split F = theta Fm with the isotropic
 *    thermal stretch theta = 1 + eps_th. The derived class receives the
 *    mechanical Green-Lagrange strain Em = (C / theta^2 - I) / 2 and
 *    returns S_m(Em) and dS_m/dEm; this class returns S = theta S_m and
 *    dS/dE = dS_m/dEm / theta.
 *
 *  Derived classes implement updateMech() instead of update(). The
 *  temperatures are still passed on, so that the derived class can
 *  evaluate its own tables (E(T), yield curves, ...) at `temp`.
 *
 *  Input (material block; values are examples):
 *
 *  @code
 *    material =
 *    {
 *      type      = "...";            // a class derived from TDepMaterial
 *      state     = "PLANE_STRAIN";
 *      temps     = [20., 200., 400.];
 *      tref      = 20.;
 *      rho       = [7.85e-9, 7.80e-9, 7.75e-9];
 *      alpha     = [1.20e-5, 1.30e-5, 1.40e-5];
 *      alphaType = "secant";         // secant | instantaneous | strain
 *    };
 *  @endcode
 *
 *  Updates (when, what and who)
 *     - [08 December 2026] First version. (RB)
 *     - [19 December 2026] material law equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef TDEP_MATERIAL_H
#define TDEP_MATERIAL_H

#include "materials/research/Material.h"
#include "materials/commercial/TempTable.h"

//-----------------------------------------------------------------------
//   class TDepMaterial
//-----------------------------------------------------------------------

/**
 * @brief Base class for temperature-dependent materials, following the
 *        ANSYS conventions for property tables and thermal expansion.
 *
 * Derived classes must implement:
 *  - updateConfig()
 *  - updateMech()
 *  - clone()
 *
 * and call TDepMaterial::configure() and TDepMaterial::getConfig()
 * from their own configure() and getConfig(). They read their own
 * temperature-dependent parameters with readTable().
 *
 * @par Thermal strain
 * \f$\boldsymbol{\varepsilon}_{th} = \varepsilon_{th}(T) \, \boldsymbol{I}\f$,
 * with \f$T_r\f$ the reference temperature (`tref`), \f$T_d\f$ the
 * definition temperature (`alphaDefTemp`, default \f$T_r\f$) and, by
 * `alphaType`,
 * \f[
 *   \varepsilon_{th}(T) =
 *   \begin{cases}
 *     \alpha(T) (T - T_d) - \alpha(T_r) (T_r - T_d) & \text{secant} \\[4pt]
 *     \displaystyle\int_{T_r}^{T} \alpha(\vartheta) \, d\vartheta & \text{instantaneous} \\[4pt]
 *     \alpha(T) - \alpha(T_r) & \text{strain}
 *   \end{cases}
 * \f]
 *
 * @par Material law
 * SMALL_STRAIN, additive split, with \f$\boldsymbol{\sigma}_m\f$ the law
 * of the derived class:
 * \f[
 *   \boldsymbol{\sigma} = \boldsymbol{\sigma}_m(\boldsymbol{\varepsilon}_m, T) , \qquad
 *   \boldsymbol{\varepsilon}_m = \boldsymbol{\varepsilon} - \boldsymbol{\varepsilon}_{th} , \qquad
 *   \frac{\partial\boldsymbol{\sigma}}{\partial\boldsymbol{\varepsilon}}
 *     = \frac{\partial\boldsymbol{\sigma}_m}{\partial\boldsymbol{\varepsilon}_m} .
 * \f]
 * LARGE_STRAIN, multiplicative split
 * \f$\boldsymbol{F} = \theta \boldsymbol{F}_m\f$ with
 * \f$\theta = 1 + \varepsilon_{th}\f$ and
 * \f$\boldsymbol{C} = \boldsymbol{F}^T \boldsymbol{F}\f$:
 * \f[
 *   \boldsymbol{E}_m = \tfrac{1}{2} \left( \theta^{-2} \boldsymbol{C} - \boldsymbol{I} \right) , \qquad
 *   \boldsymbol{S} = \theta \, \boldsymbol{S}_m(\boldsymbol{E}_m, T) , \qquad
 *   \frac{\partial\boldsymbol{S}}{\partial\boldsymbol{E}}
 *     = \frac{1}{\theta} \frac{\partial\boldsymbol{S}_m}{\partial\boldsymbol{E}_m} .
 * \f]
 */

class TDepMaterial : public Material
{
 public:

  typedef TDepMaterial Self;   ///< This class
  typedef Material     Super;  ///< Base class

  /// Definition of the thermal expansion input (`alphaType`).
  enum AlphaType
  {
    SECANT,         ///< ANSYS ALPX: secant coefficient
    INSTANTANEOUS,  ///< ANSYS CTEX: instantaneous coefficient
    THERMAL_STRAIN  ///< ANSYS THSX: thermal strain
  };

  static const char* TEMPS_PROP;         ///< "temps": shared table temperatures
  static const char* TREF_PROP;          ///< "tref": reference temperature
  static const char* ALPHA_PROP;         ///< "alpha": thermal expansion
  static const char* ALPHA_TYPE_PROP;    ///< "alphaType": secant | instantaneous | strain
  static const char* ALPHA_DEFTEMP_PROP; ///< "alphaDefTemp": definition temperature of the secant alpha

  /**
   * @brief Constructor; no thermal expansion, tref = 0, rho = 0.
   *
   * @param rank        Spatial dimension (1, 2 or 3)
   * @param globdat     Global data container
   * @param kinematics  SMALL_STRAIN or LARGE_STRAIN
   */
  explicit TDepMaterial
  (
    const idx_t       rank,
    const Properties& globdat,
    const Kinematics  kinematics
  );

  /**
   * @brief Copy constructor, used by clone().
   *
   * The tables are shared (they do not change after configure()),
   * but the copy gets its own work space, so that the copy and the
   * original can be updated independently.
   */
  TDepMaterial

    (const TDepMaterial& rhs);

  /**
   * @brief Read `state`, `temps`, `tref`, `rho` and the thermal
   *        expansion. Does not call updateConfig().
   */
  virtual void configure
  (
    const Properties& props,
    const Properties& globdat
  ) override;

  virtual void getConfig
  (
    const Properties& conf,
    const Properties& globdat
  ) const override;

  /**
   * @brief Remove the thermal strain and call updateMech().
   *
   * See the table at the top of this file for what updateMech()
   * receives and how its result is mapped back.
   */
  virtual void update
  (
    Vector&       stress,
    Matrix&       stiff,
    const Vector& strain0,
    const Vector& strain,
    const double& time0,
    const double& time,
    const double& temp0,
    const double& temp,
    const idx_t   ipoint
  ) override;

  /**
   * @brief `true` if any parameter depends on temperature, or if a
   *        thermal expansion is defined.
   *
   * Derived classes with their own tables override this and also
   * return the result of TDepMaterial::isTempDependent().
   */
  virtual bool isTempDependent() const;

  /// `true` if a thermal expansion is defined.
  bool hasThermalStrain() const
  {
    return hasAlpha_;
  }

  /// Reference (strain-free) temperature (property `tref`).
  double getRefTemp() const
  {
    return tref_;
  }

  /// Mass density at temperature T. getDensity() returns rho(tref).
  double getDensity

    (const double T) const
  {
    return rhoTable_.eval(T);
  }

  using Material::getDensity;

  /// Shared table temperatures (property `temps`; may be empty).
  const Vector& getTemps() const
  {
    return temps_;
  }

  /// Scalar thermal strain eps_th(T); zero without expansion.
  double thermalStrain

    (const double T) const;

  /**
   * @brief Thermal strain in Voigt form (engineering shear).
   *
   * Normal components get eps_th(T), shear components zero. In 2D
   * the zz component is included in plane strain and axisymmetry
   * (hoop), and left zero in plane stress. Small strain only.
   */
  virtual void getThermalStrain

    (Vector&      epsTh,
     const double T) const;

 protected:

  virtual ~TDepMaterial();

  /**
   * @brief Constitutive update for the mechanical strain.
   *
   * Same arguments as Material::update(), with `strain0` and
   * `strain` the mechanical strains at `temp0` and `temp`.
   * SMALL_STRAIN: return the Cauchy stress and d sigma / d eps.
   * LARGE_STRAIN: return S_m and dS_m / dEm.
   */
  virtual void updateMech
  (
    Vector&       stress,
    Matrix&       stiff,
    const Vector& strain0,
    const Vector& strain,
    const double& time0,
    const double& time,
    const double& temp0,
    const double& temp,
    const idx_t   ipoint
  ) = 0;

  /**
   * @brief Read a temperature-dependent parameter of a derived class.
   *
   * Accepts the three forms of TempTable, with `temps` as the shared
   * temperatures.
   *
   * @return `true` if the property was given.
   */
  bool readTable
  (
    TempTable&        table,
    const Properties& props,
    const String&     name,
    const double      lbound,
    const double      ubound
  ) const;

 private:

  /// Thermal strain function th(T); eps_th(T) = th(T) - th(tref).
  double thermalFunc_

    (const double T) const;

  /// Map E to the mechanical Em = (C / theta^2 - I) / 2 (large strain).
  void toMechGreen_

    (Vector&       em,
     const Vector& e,
     const double  theta) const;

  /// Loop bound of the normal Voigt components that get eps_th.
  idx_t normalCount_() const;

  static const char* alphaTypeName_

    (const AlphaType type);

 protected:

  Vector      temps_;        ///< Shared table temperatures (`temps`)
  double      tref_;         ///< Reference temperature (`tref`)
  TempTable   rhoTable_;     ///< Density rho(T) (`rho`)

 private:

  bool        hasAlpha_;     ///< `true` if `alpha` was given
  AlphaType   alphaType_;    ///< Definition of `alpha`
  TempTable   alpha_;        ///< Thermal expansion table
  double      alphaDefTemp_; ///< Definition temperature of a secant alpha

  // Work space of update(); resized on first use.
  Vector      mech0_;        ///< mechanical strain at temp0
  Vector      mech_;         ///< mechanical strain at temp
};

#endif
