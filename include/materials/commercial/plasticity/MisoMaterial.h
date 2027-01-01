/** @file MisoMaterial.h
 *  @brief Multilinear isotropic hardening, temperature dependent.
 *
 *  von Mises yield with isotropic hardening. The hardening curve is
 *  given as stress-strain points at one or more temperatures (see
 *  CurveTable). At a temperature between two curves, the yield stress
 *  at a given equivalent plastic strain is interpolated linearly between
 *  the two curves; outside the range of the curve temperatures the
 *  nearest curve is used. After the last point of a curve the material
 *  is perfectly plastic.
 *
 *  Input:
 *
 *  @code
 *    material =
 *    {
 *      type       = "MISO";
 *      state      = "PLANE_STRAIN";        // or AXISYMMETRIC; 1D and 3D too
 *      temps      = [20., 400.];           // of the elastic tables
 *      young      = [2.0e5, 1.7e5];
 *      poisson    = 0.3;
 *      alpha      = 1.2e-5;                // optional (TDepMaterial)
 *      tref       = 20.;
 *
 *      curveTemps = [20., 400.];           // of the curves
 *      strainType = "plastic";             // or "total"
 *      curve0 = { strain = [0., 0.002, 0.01, 0.05]; stress = [250., 280., 320., 360.]; };
 *      curve1 = { strain = [0., 0.004, 0.02];       stress = [180., 200., 215.];       };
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

#ifndef MISO_MATERIAL_H
#define MISO_MATERIAL_H

#include "materials/commercial/plasticity/CurveTable.h"
#include "materials/commercial/plasticity/IsoHardeningMaterial.h"

//-----------------------------------------------------------------------
//   class MisoMaterial
//-----------------------------------------------------------------------

/**
 * @brief Multilinear isotropic hardening (type `MISO`).
 *
 * @par Material law
 * The law of IsoHardeningMaterial with a piecewise linear hardening
 * curve. Between the points
 * \f$(\bar{\varepsilon}_{p,k}, \sigma_k)\f$ of a curve
 * \f[
 *   \sigma_y(\bar{\varepsilon}_p) = \sigma_k + H_k \,
 *     (\bar{\varepsilon}_p - \bar{\varepsilon}_{p,k}) , \qquad
 *   H_k = \frac{\sigma_{k+1} - \sigma_k}{\bar{\varepsilon}_{p,k+1} - \bar{\varepsilon}_{p,k}} ,
 * \f]
 * and \f$H = 0\f$ after the last point. Between the curve temperatures
 * \f$T_i\f$ and \f$T_{i+1}\f$
 * \f[
 *   \sigma_y(\bar{\varepsilon}_p, T) = (1 - \xi) \, \sigma_y^{(i)}(\bar{\varepsilon}_p)
 *     + \xi \, \sigma_y^{(i+1)}(\bar{\varepsilon}_p) , \qquad
 *   \xi = \frac{T - T_i}{T_{i+1} - T_i} .
 * \f]
 */

class MisoMaterial : public IsoHardeningMaterial
{
 public:

  typedef MisoMaterial         Self;   ///< This class
  typedef IsoHardeningMaterial Super;  ///< Base class

  /**
   * @brief Constructor; the properties are read by configure().
   *
   * @param rank     Number of space dimensions
   * @param globdat  Global data
   */
  explicit MisoMaterial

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

  virtual ~MisoMaterial();

 private:

  CurveTable  curves_;  ///< hardening curves (plastic strain form)
};

#endif
