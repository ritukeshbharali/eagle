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
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [03 December 2026] Ported to the eagle Material interface,
 *       without the phase-field overloads; S and dS/dE are computed
 *       directly in update(). (RB)
 *     - [19 December 2026] material law equations in the docstring
 *       (MathJax). (RB)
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
 * See the description of this file for the input properties.
 *
 * @par Material law
 * Strain energy, with \f$\boldsymbol{C} = \boldsymbol{I} + 2 \boldsymbol{E}\f$,
 * \f$I_1 = \mathrm{tr}(\boldsymbol{C})\f$, \f$J = \sqrt{\det\boldsymbol{C}}\f$
 * and \f$\kappa = \lambda + \tfrac{2}{3} \mu\f$:
 * \f[
 *   \Psi = \frac{\mu}{2} \left( J^{-2/3} I_1 - 3 \right)
 *        + \frac{\kappa}{2} \left( \ln J \right)^2 .
 * \f]
 * 2nd Piola-Kirchhoff stress:
 * \f[
 *   \boldsymbol{S} = \frac{\partial\Psi}{\partial\boldsymbol{E}}
 *     = \mu J^{-2/3} \left( \boldsymbol{I} - \tfrac{1}{3} I_1 \boldsymbol{C}^{-1} \right)
 *     + \kappa \ln J \, \boldsymbol{C}^{-1} .
 * \f]
 * Tangent \f$\mathbb{D} = \partial\boldsymbol{S} / \partial\boldsymbol{E}\f$,
 * with
 * \f$\mathcal{C}_{IJKL} = C^{-1}_{IK} C^{-1}_{JL} + C^{-1}_{IL} C^{-1}_{JK}\f$:
 * \f[
 *   \mathbb{D}_{IJKL} = \mu J^{-2/3} \left[ \tfrac{1}{3} I_1 \, \mathcal{C}_{IJKL}
 *     + \tfrac{2}{9} I_1 \, C^{-1}_{IJ} C^{-1}_{KL}
 *     - \tfrac{2}{3} \left( \delta_{IJ} C^{-1}_{KL} + C^{-1}_{IJ} \delta_{KL} \right) \right]
 *     + \kappa \left[ C^{-1}_{IJ} C^{-1}_{KL} - \ln J \, \mathcal{C}_{IJKL} \right] .
 * \f]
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
