/** @file BkinMaterial.h
 *  @brief Bilinear kinematic hardening, temperature dependent.
 *
 *  The input is the yield stress sigma_y(T) and the tangent modulus
 *  E_t(T), the slope of the uniaxial curve after yield. It is the sublayer model (see
 *  KinHardeningMaterial) with one yielding sublayer and one elastic
 *  sublayer; for the deviatoric response this is exactly linear
 *  (Prager) kinematic hardening with hardening modulus
 *  H = E E_t / (E - E_t). Under uniaxial loading the reverse yield
 *  occurs after a stress change of 2 sigma_y.
 *
 *  Input:
 *
 *  @code
 *    material =
 *    {
 *      type           = "BKIN";
 *      temps          = [20., 400.];
 *      young          = [2.0e5, 1.7e5];
 *      poisson        = 0.3;
 *      yieldStress    = [250., 180.];
 *      tangentModulus = [2.0e3, 1.0e3];
 *    };
 *  @endcode
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [09 December 2026] First version. (RB)
 *     - [19 December 2026] material law equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef BKIN_MATERIAL_H
#define BKIN_MATERIAL_H

#include "materials/commercial/plasticity/KinHardeningMaterial.h"

//-----------------------------------------------------------------------
//   class BkinMaterial
//-----------------------------------------------------------------------

/**
 * @brief Bilinear kinematic hardening (type `BKIN`).
 *
 * @par Material law
 * The sublayer model of KinHardeningMaterial with the single point
 * \f$(\sigma_y / E, \sigma_y)\f$ and the slope \f$E_t\f$ after it, so (2D
 * and 3D)
 * \f[
 *   \sigma_{y,1} = \sigma_y(T) , \qquad
 *   w_1 = \frac{E - E_t}{E - \tfrac{1}{3} (1 - 2\nu) E_t} , \qquad
 *   w_{el} = 1 - w_1 .
 * \f]
 * At constant temperature this equals linear (Prager) kinematic
 * hardening with back stress \f$\boldsymbol{\beta}\f$:
 * \f[
 *   f = \sqrt{\tfrac{3}{2} \, (\boldsymbol{s} - \boldsymbol{\beta}) : (\boldsymbol{s} - \boldsymbol{\beta})}
 *     - \sigma_y \le 0 , \qquad
 *   \dot{\boldsymbol{\beta}} = \tfrac{2}{3} H \, \dot{\boldsymbol{\varepsilon}}_p , \qquad
 *   H = \frac{E E_t}{E - E_t} .
 * \f]
 */

class BkinMaterial : public KinHardeningMaterial
{
 public:

  typedef BkinMaterial         Self;   ///< This class
  typedef KinHardeningMaterial Super;  ///< Base class

  static const char* YIELD_PROP;    ///< "yieldStress": sigma_y(T)
  static const char* TANGENT_PROP;  ///< "tangentModulus": E_t(T)

  /**
   * @brief Constructor; the properties are read by configure().
   *
   * @param rank     Number of space dimensions
   * @param globdat  Global data
   */
  explicit BkinMaterial

    (const idx_t rank, const Properties& globdat);

  virtual void configure

    (const Properties& props, const Properties& globdat) override;

  virtual void getConfig

    (const Properties& conf, const Properties& globdat) const override;

  virtual void updateConfig() override;

  virtual bool isTempDependent() const override;

  virtual Ref<Material> clone() const override;

  virtual idx_t layerCount() const override;

  virtual void getCurve

    (Vector&      eps,
     Vector&      sig,
     double&      finalSlope,
     const double T) const override;

 protected:

  virtual ~BkinMaterial();

 private:

  TempTable  yield_;    ///< sigma_y(T)
  TempTable  tangent_;  ///< E_t(T)
};

#endif
