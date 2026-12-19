/** @file BisoMaterial.h
 *  @brief Bilinear isotropic hardening (ANSYS `TB,BISO`), temperature
 *         dependent.
 *
 *  von Mises yield with linear isotropic hardening. As for ANSYS BISO
 *  the input is the yield stress sigma_y(T) (C1) and the tangent
 *  modulus E_t(T) (C2), the slope of the uniaxial stress-strain curve
 *  after yield. The yield stress at equivalent plastic strain p is
 *
 *    sigma_y(T) + H(T) p,   H = E E_t / (E - E_t),
 *
 *  with E = E(T). E_t must be smaller than E at every temperature.
 *
 *  Input:
 *
 *  @code
 *    material =
 *    {
 *      type           = "BISO";
 *      temps          = [20., 400.];
 *      young          = [2.0e5, 1.7e5];
 *      poisson        = 0.3;
 *      yieldStress    = [250., 180.];    // C1
 *      tangentModulus = [2.0e3, 1.0e3];  // C2
 *    };
 *  @endcode
 *
 *  `yieldStress` and `tangentModulus` are TempTables (a constant, an
 *  array on `temps`, or a `{ temps; values; }` block).
 *
 *  Updates (when, what and who)
 *     - [09 December 2026] First version. (RB)
 *     - [19 December 2026] material law equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef BISO_MATERIAL_H
#define BISO_MATERIAL_H

#include "materials/commercial/plasticity/IsoHardeningMaterial.h"

//-----------------------------------------------------------------------
//   class BisoMaterial
//-----------------------------------------------------------------------

/**
 * @brief Bilinear isotropic hardening (type `BISO`).
 *
 * @par Material law
 * The law of IsoHardeningMaterial with the linear hardening curve
 * \f[
 *   \sigma_y(\bar{\varepsilon}_p, T) = \sigma_{y0}(T) + H(T) \, \bar{\varepsilon}_p , \qquad
 *   H = \frac{E E_t}{E - E_t} ,
 * \f]
 * with \f$\sigma_{y0}\f$ the `yieldStress` and \f$E_t\f$ the
 * `tangentModulus`.
 */

class BisoMaterial : public IsoHardeningMaterial
{
 public:

  typedef BisoMaterial         Self;   ///< This class
  typedef IsoHardeningMaterial Super;  ///< Base class

  static const char* YIELD_PROP;    ///< "yieldStress": sigma_y(T) (C1)
  static const char* TANGENT_PROP;  ///< "tangentModulus": E_t(T) (C2)

  /**
   * @brief Constructor; the properties are read by configure().
   *
   * @param rank     Number of space dimensions
   * @param globdat  Global data
   */
  explicit BisoMaterial

    (const idx_t rank, const Properties& globdat);

  virtual void configure

    (const Properties& props, const Properties& globdat) override;

  virtual void getConfig

    (const Properties& conf, const Properties& globdat) const override;

  virtual void updateConfig() override;

  virtual bool isTempDependent() const override;

  virtual Ref<Material> clone() const override;

  virtual double yieldStress

    (const double p,
     const double T,
     double&      slope,
     double&      pNext) const override;

 protected:

  virtual ~BisoMaterial();

 private:

  TempTable  yield_;    ///< sigma_y(T)
  TempTable  tangent_;  ///< E_t(T)
};

//-----------------------------------------------------------------------
//   related functions
//-----------------------------------------------------------------------

/**
 * @brief Throws a property error unless E_t(T) < E(T) for all T.
 *
 * Both are piecewise linear and constant outside their ranges, so it
 * is enough to check the table temperatures of both.
 */
void checkTangentModulus

  (const Properties& props,
   const char*       name,
   const TempTable&  tangent,
   const TempTable&  young);

#endif
