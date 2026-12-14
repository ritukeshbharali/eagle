/** @file NeoHookeMaterial.h
 *  @brief Compressible Neo-Hookean hyperelastic material (large strain).
 *
 *  Uses an isochoric-volumetric split:
 *
 *    Psi = Psi_dev + Psi_vol
 *
 *    Psi_dev = mu/2 ( J^(-2/3) I1 - 3 )
 *    Psi_vol = kappa/2 (ln J)^2
 *
 *  with kappa = lambda + 2 mu / 3.
 *
 *  This is a LARGE_STRAIN material (see Material.h): update() takes the
 *  Green-Lagrange strain E and returns the 2nd Piola-Kirchhoff stress S
 *  and the consistent tangent dS/dE, all in Voigt form.
 *
 *  Input:
 *
 *    material =
 *    {
 *      type   = "NeoHooke";
 *      lambda = 1.2e4;           // Lame parameter
 *      mu     = 8.0e3;           // shear modulus, > 0
 *      state  = "PLANE_STRAIN";  // 2D: PLANE_STRAIN or AXISYMMETRIC
 *      rho    = 0.0;             // optional mass density
 *    };
 *
 *  Updates (when, what and who)
 *     - [03 December 2026] Ported to the eagle Material interface,
 *       without the phase-field overloads; S and dS/dE are computed
 *       directly in update(). (RB)
 */

#ifndef NEOHOOKE_MATERIAL_H
#define NEOHOOKE_MATERIAL_H

#include "materials/research/Material.h"

//-----------------------------------------------------------------------
//   class NeoHookeMaterial
//-----------------------------------------------------------------------

/**
 * @brief Compressible Neo-Hookean hyperelastic material (LARGE_STRAIN).
 *
 * See the description of this file for the strain energy and the
 * input properties.
 */
class NeoHookeMaterial : public Material
{
 public:

  static const char*      LAMBDA_PROP;  ///< "lambda": Lame parameter
  static const char*      MU_PROP;      ///< "mu": shear modulus

  /**
   * @brief Constructor; sets default parameters.
   *
   * @param rank     Spatial dimension (2 or 3)
   * @param globdat  Global data container
   */
  explicit                NeoHookeMaterial

    (const idx_t          rank,
     const Properties&    globdat);

  virtual void            configure

    (const Properties&    props,
     const Properties&    globdat);

  virtual void            getConfig

    (const Properties&    conf,
     const Properties&    globdat) const;

  virtual void            updateConfig();

  /**
   * @brief Green-Lagrange strain in, 2nd Piola-Kirchhoff stress out.
   *
   * The response is path independent, so strain0, the times and the
   * temperatures are not used.
   */
  virtual void            update

    (Vector&              stress,     // 2nd Piola-Kirchhoff stress S
     Matrix&              stiff,      // material tangent dS/dE
     const Vector&        strain0,    // prev. step Green-Lagrange strain
     const Vector&        strain,     // current Green-Lagrange strain
     const double&        time0,
     const double&        time,
     const double&        temp0,
     const double&        temp,
     const idx_t          ipoint);

  virtual Ref<Material>   clone() const;

 protected:

  virtual                ~NeoHookeMaterial();

 private:

  double                  lambda_;  ///< Lame parameter
  double                  mu_;      ///< Shear modulus
  double                  kappa_;   ///< Bulk modulus, lambda + 2/3 mu
};

#endif
