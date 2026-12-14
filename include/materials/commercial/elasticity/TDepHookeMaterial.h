/** @file TDepHookeMaterial.h
 *  @brief Temperature-dependent isotropic linear elastic material
 *         (ANSYS `MP,EX` / `MP,NUXY` with `MPTEMP`, or `TB,ELAS,,,,ISO`).
 *
 *  The Young's modulus and the Poisson's ratio are tables in the
 *  temperature (see TempTable): each is interpolated linearly between
 *  its table temperatures and constant outside the range, and the
 *  stiffness matrix is built from the two interpolated values, as ANSYS
 *  does. The stress is the total form
 *
 *    sigma = D(T) (eps - eps_th(T)),
 *
 *  so the stress depends only on the current strain and temperature,
 *  not on the path. The thermal strain eps_th, the density and the
 *  reference temperature are handled by TDepMaterial.
 *
 *  Input:
 *
 *  @code
 *    material =
 *    {
 *      type      = "TDepHooke";
 *      state     = "PLANE_STRAIN";      // 2D: PLANE_STRAIN, PLANE_STRESS
 *                                       //     or AXISYMMETRIC
 *      temps     = [20., 200., 400.];   // shared temperatures (MPTEMP)
 *      young     = [2.10e5, 1.95e5, 1.80e5];
 *      poisson   = 0.3;                 // a constant is allowed
 *      tref      = 20.;                 // optional, default 0
 *      alpha     = 1.2e-5;              // optional thermal expansion
 *      alphaType = "secant";            // secant | instantaneous | strain
 *      rho       = 7.85e-9;             // optional, may be a table
 *      area      = 1.0;                 // 1D only, constant
 *    };
 *  @endcode
 *
 *  Any of `young`, `poisson`, `alpha` and `rho` can also be given as a
 *  sub-block with its own temperatures,
 *  `{ temps = [...]; values = [...]; }`.
 *
 *  With constant `young` and `poisson` the material gives the same
 *  stress and stiffness as HookeMaterial (plus the thermal strain).
 *
 *  Updates (when, what and who)
 *     - [08 December 2026] First version. (RB)
 */

#ifndef TDEP_HOOKE_MATERIAL_H
#define TDEP_HOOKE_MATERIAL_H

#include "materials/commercial/TDepMaterial.h"

//-----------------------------------------------------------------------
//   class TDepHookeMaterial
//-----------------------------------------------------------------------

/**
 * @brief Temperature-dependent isotropic linear elastic material
 *        (SMALL_STRAIN).
 *
 * The stiffness matrix D(T) is kept for the last temperature it was
 * built for, and rebuilt only when the temperature changes. With
 * constant `young` and `poisson` it is built once, by updateConfig().
 */

class TDepHookeMaterial : public TDepMaterial
{
 public:

  typedef TDepHookeMaterial Self;
  typedef TDepMaterial      Super;

  static const char* YOUNG_PROP;    ///< "young": Young's modulus E(T) (ANSYS EX)
  static const char* POISSON_PROP;  ///< "poisson": Poisson's ratio nu(T) (ANSYS NUXY), in (-1, 0.5)
  static const char* AREA_PROP;     ///< "area": cross-section area (1D only)

  /**
   * @brief Constructor; sets E = 1, nu = 0, area = 1, so the
   *        material is valid without configure().
   *
   * @param rank     Spatial dimension (1, 2 or 3)
   * @param globdat  Global data container
   */
  explicit TDepHookeMaterial

    (const idx_t rank, const Properties& globdat);

  /// Copy constructor; the copy gets its own stiffness cache.
  TDepHookeMaterial

    (const TDepHookeMaterial& rhs);

  virtual void configure

    (const Properties& props, const Properties& globdat) override;

  virtual void getConfig

    (const Properties& conf, const Properties& globdat) const override;

  virtual void updateConfig() override;

  virtual bool isTempDependent() const override;

  virtual Ref<Material> clone() const override;

  /// Elastic stiffness matrix D(T) (Voigt form; a new matrix).
  Matrix getStiffMat

    (const double T) const;

  /// Young's modulus at temperature T.
  double getYoung

    (const double T) const
  {
    return young_.eval(T);
  }

  /// Poisson's ratio at temperature T.
  double getPoisson

    (const double T) const
  {
    return poisson_.eval(T);
  }

 protected:

  virtual ~TDepHookeMaterial();

  /**
   * @brief sigma = D(T) eps_mech, stiff = D(T).
   *
   * `strain` is the mechanical strain (TDepMaterial removed the
   * thermal strain); D is evaluated at `temp`.
   */
  virtual void updateMech

    (Vector&       stress,
     Matrix&       stiff,
     const Vector& strain0,
     const Vector& strain,
     const double& time0,
     const double& time,
     const double& temp0,
     const double& temp,
     const idx_t   ipoint) override;

 private:

  /**
   * @brief Build D for the given E and nu: E * area in 1D, the 3D
   *        matrix in 3D, and in 2D the plane strain / axisymmetric
   *        (xx, yy, zz, xy) or the plane stress matrix.
   */
  void computeStiffMat_

    (Matrix&      d,
     const double e,
     const double nu) const;

  /// Make stiffMat_ the matrix at temperature T.
  void setStiffTemp_

    (const double T);

 private:

  TempTable young_;      ///< Young's modulus E(T)
  TempTable poisson_;    ///< Poisson's ratio nu(T)
  double    area_;       ///< Cross-section area (1D only)

  Matrix    stiffMat_;   ///< D at stiffTemp_
  double    stiffTemp_;  ///< Temperature of stiffMat_
  bool      stiffValid_; ///< `false` until stiffMat_ is built
};

#endif
