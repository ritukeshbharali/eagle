/** @file HookeMaterial.h
 *  @brief Isotropic linear elastic (Hooke) material.
 *
 *  Input:
 *
 *  @code
 *    material =
 *    {
 *      type    = "Hooke";
 *      young   = 20.e3;
 *      poisson = 0.18;
 *      state   = "PLANE_STRAIN";  // 2D: PLANE_STRAIN, PLANE_STRESS
 *                                 //     or AXISYMMETRIC
 *      area    = 1.0;             // 1D only
 *      rho     = 0.0;             // optional mass density
 *    };
 *  @endcode
 */

#ifndef HOOKE_MATERIAL_H
#define HOOKE_MATERIAL_H

#include "materials/research/Material.h"

//-----------------------------------------------------------------------
//   class HookeMaterial
//-----------------------------------------------------------------------

/**
 * @brief Isotropic linear elastic material (SMALL_STRAIN).
 *
 * update() takes the small strain and returns the Cauchy stress
 * sigma = D eps, in Voigt form (see Material.h). D is built once, by
 * updateConfig(), for the rank and the 2D state of the material.
 */

class HookeMaterial : public Material
{
 public:
  static const char* YOUNG_PROP;    ///< "young": Young's modulus
  static const char* POISSON_PROP;  ///< "poisson": Poisson's ratio, in [0, 0.5)
  static const char* AREA_PROP;     ///< "area": cross-section area (1D only)

  /**
   * @brief Constructor; sets E = 1, nu = 0, area = 1 and builds the
   *        stiffness matrix, so the material is valid without
   *        configure().
   *
   * @param rank     Spatial dimension (1, 2 or 3)
   * @param globdat  Global data container
   */
  explicit HookeMaterial

    (const idx_t rank, const Properties& globdat);

  virtual void configure

    (const Properties& props, const Properties& globdat);

  virtual void getConfig

    (const Properties& conf, const Properties& globdat) const;

  virtual void updateConfig();

  virtual void update

    (Vector& stress,        // Cauchy stress vector
     Matrix& stiff,         // material tangent stiffness
     const Vector& strain0, // prev. step strain
     const Vector& strain,  // current strain
     const double& time0,   // prev. step time
     const double& time,    // current time
     const double& temp0,   // prev. step temperature
     const double& temp,    // current temperature
     const idx_t ipoint     // material point
    );

  /** @brief Return the elastic stiffness matrix D (Voigt form). */
  virtual Matrix getStiffMat() const;

  /** @brief Return Young's modulus (property `young`). */
  double getYoung() const
  {
    return young_;
  }

  /** @brief Return Poisson's ratio (property `poisson`). */
  double getPoisson() const
  {
    return poisson_;
  }

  virtual Ref<Material> clone() const;

 protected:
  virtual ~HookeMaterial();

 protected:

  // Material parameters
  double young_;     ///< Young's modulus
  double poisson_;   ///< Poisson's ratio
  double area_;      ///< Cross-section area (1D only)

  Matrix stiffMat_;  ///< Elastic stiffness matrix D

 protected:
  /**
   * @brief Build stiffMat_: E * area in 1D, the 3D matrix in 3D, and
   *        in 2D the plane strain / axisymmetric (xx, yy, zz, xy) or
   *        the plane stress matrix.
   */
  void computeStiffMat_();
};

#endif
