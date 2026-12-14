/** @file BkinMaterial.h
 *  @brief Bilinear kinematic hardening (ANSYS `TB,BKIN`), temperature
 *         dependent.
 *
 *  As for ANSYS BKIN the input is the yield stress sigma_y(T) (C1) and
 *  the tangent modulus E_t(T) (C2). It is the sublayer model (see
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
 *      yieldStress    = [250., 180.];    // C1
 *      tangentModulus = [2.0e3, 1.0e3];  // C2
 *    };
 *  @endcode
 *
 *  Updates (when, what and who)
 *     - [09 December 2026] First version. (RB)
 */

#ifndef BKIN_MATERIAL_H
#define BKIN_MATERIAL_H

#include "materials/commercial/plasticity/KinHardeningMaterial.h"

//-----------------------------------------------------------------------
//   class BkinMaterial
//-----------------------------------------------------------------------

/// Bilinear kinematic hardening (type `BKIN`).

class BkinMaterial : public KinHardeningMaterial
{
 public:

  typedef BkinMaterial         Self;
  typedef KinHardeningMaterial Super;

  static const char* YIELD_PROP;    ///< "yieldStress": sigma_y(T) (C1)
  static const char* TANGENT_PROP;  ///< "tangentModulus": E_t(T) (C2)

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
