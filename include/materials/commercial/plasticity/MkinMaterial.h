/** @file MkinMaterial.h
 *  @brief Multilinear kinematic hardening (ANSYS `TB,MKIN` / `TB,KINH`
 *         / `TB,PLAS,,,,KINH`), temperature dependent.
 *
 *  Besseling sublayer model (see KinHardeningMaterial). The uniaxial
 *  stress-strain curve is given at one or more temperatures (see
 *  CurveTable); all curves must have the same number of points, one per
 *  sublayer. At a temperature between two curves, the curve is
 *  interpolated point by point (plastic strain and stress), and the
 *  total strain of point k is eps_p,k + sigma_k / E(T). After the last
 *  point the material is perfectly plastic.
 *
 *  The slope of every curve must not increase from one segment to the
 *  next (otherwise a sublayer weight is negative).
 *
 *  Input:
 *
 *  @code
 *    material =
 *    {
 *      type       = "MKIN";
 *      state      = "PLANE_STRAIN";        // or AXISYMMETRIC; 1D and 3D too
 *      temps      = [20., 400.];
 *      young      = [2.0e5, 1.7e5];
 *      poisson    = 0.3;
 *
 *      curveTemps = [20., 400.];           // TBTEMP
 *      strainType = "total";               // as TB,MKIN; or "plastic"
 *      curve0 = { strain = [0.00125, 0.005, 0.02]; stress = [250., 300., 340.]; };
 *      curve1 = { strain = [0.00106, 0.005, 0.02]; stress = [180., 220., 250.]; };
 *    };
 *  @endcode
 *
 *  Updates (when, what and who)
 *     - [09 December 2026] First version. (RB)
 *     - [19 December 2026] material law equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef MKIN_MATERIAL_H
#define MKIN_MATERIAL_H

#include "materials/commercial/plasticity/CurveTable.h"
#include "materials/commercial/plasticity/KinHardeningMaterial.h"

//-----------------------------------------------------------------------
//   class MkinMaterial
//-----------------------------------------------------------------------

/**
 * @brief Multilinear kinematic hardening (type `MKIN`).
 *
 * @par Material law
 * The sublayer model of KinHardeningMaterial, with one sublayer per
 * point \f$(\varepsilon_{p,k}, \sigma_k)\f$ of the uniaxial curve at
 * temperature \f$T\f$. In total strain the points and the slopes are
 * \f[
 *   \varepsilon_k = \varepsilon_{p,k} + \frac{\sigma_k}{E(T)} , \qquad
 *   E_{t,k} = \frac{\sigma_{k+1} - \sigma_k}{\varepsilon_{k+1} - \varepsilon_k} , \qquad
 *   E_{t,N} = 0 ,
 * \f]
 * so there is no elastic sublayer (\f$w_{el} = 0\f$) and the material is
 * perfectly plastic after the last point.
 */

class MkinMaterial : public KinHardeningMaterial
{
 public:

  typedef MkinMaterial         Self;   ///< This class
  typedef KinHardeningMaterial Super;  ///< Base class

  /**
   * @brief Constructor; the properties are read by configure().
   *
   * @param rank     Number of space dimensions
   * @param globdat  Global data
   */
  explicit MkinMaterial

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

  virtual ~MkinMaterial();

 private:

  CurveTable  curves_;  ///< curves (plastic strain form)
};

#endif
