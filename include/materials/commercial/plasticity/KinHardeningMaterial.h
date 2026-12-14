/** @file KinHardeningMaterial.h
 *  @brief Base class of the von Mises plasticity materials with
 *         kinematic hardening (ANSYS BKIN and MKIN), using the
 *         Besseling sublayer (overlay) model.
 *
 *  The material is a set of sublayers that all have the total strain
 *  and the elastic constants of the material. Each sublayer k is
 *  elastic-perfectly plastic with von Mises yield stress sy_k and
 *  weight w_k (sum w_k = 1), and the stress is
 *
 *    sigma = sum_k w_k sigma_k,   D = sum_k w_k D_k.
 *
 *  The sublayers yield one after the other, which reproduces a
 *  multilinear uniaxial curve and gives a Bauschinger effect
 *  (kinematic hardening).
 *
 *  The derived class gives the uniaxial curve at temperature T as
 *  points (eps_k, sigma_k) in total strain, k = 1..N, the first on the
 *  elastic line, and the slope after the last point (0 for MKIN:
 *  perfectly plastic; E_t for BKIN). With E_t,k the slope after point k:
 *
 *    3D, 2D : W_k  = (E - E_t,k) / (E - (1 - 2 nu) E_t,k / 3)
 *             sy_k = (3 E eps_k - (1 - 2 nu) sigma_k) / (2 (1 + nu))
 *    1D     : W_k  = (E - E_t,k) / E,   sy_k = E eps_k
 *
 *  and w_k = W_k - W_{k-1}, as in the ANSYS Theory Reference. A slope
 *  after the last point > 0 adds a purely elastic sublayer of weight
 *  1 - W_N. The weights are >= 0 only for a curve whose slope does not
 *  increase; other curves are rejected.
 *
 *  Temperature: the curve, the weights and the yield stresses are
 *  evaluated at the current temperature, and the sublayer plastic
 *  strains of the last converged step are kept. A sublayer that is
 *  outside its (new) yield surface returns to it. This is the ANSYS
 *  default for MKIN and BKIN (TBOPT = 0, no stress relaxation with
 *  temperature). Rice's model (TBOPT = 2 for MKIN, 1 for BKIN) is not
 *  implemented.
 *
 *  History per point: the plastic strain of each yielding sublayer (6
 *  tensor components each; 1D: one).
 *
 *  Updates (when, what and who)
 *     - [09 December 2026] First version. (RB)
 */

#ifndef KIN_HARDENING_MATERIAL_H
#define KIN_HARDENING_MATERIAL_H

#include "materials/commercial/plasticity/TDepPlasticityMaterial.h"

//-----------------------------------------------------------------------
//   class KinHardeningMaterial
//-----------------------------------------------------------------------

/**
 * @brief von Mises plasticity with kinematic hardening (sublayer
 *        model).
 *
 * Derived classes implement layerCount(), getCurve(), clone() and
 * updateConfig() (which must call allocHistory_()).
 */

class KinHardeningMaterial : public TDepPlasticityMaterial
{
 public:

  typedef KinHardeningMaterial   Self;
  typedef TDepPlasticityMaterial Super;

  explicit KinHardeningMaterial

    (const idx_t rank, const Properties& globdat);

  /// Copy constructor; the copy gets its own sublayer cache.
  KinHardeningMaterial

    (const KinHardeningMaterial& rhs);

  /// Number of yielding sublayers (curve points), N.
  virtual idx_t layerCount() const = 0;

  /**
   * @brief Uniaxial curve at temperature T.
   *
   * @param[out] eps         Total strains of the N points
   * @param[out] sig         Stresses of the N points
   * @param[out] finalSlope  Slope after the last point (>= 0)
   * @param[in]  T           Temperature
   */
  virtual void getCurve

    (Vector&      eps,
     Vector&      sig,
     double&      finalSlope,
     const double T) const = 0;

  /**
   * @brief Sublayer weights and yield stresses at temperature T.
   *
   * @param[out] w         Weights of the N yielding sublayers
   * @param[out] sy        Yield stresses of the N yielding sublayers
   * @param[out] wElastic  Weight of the elastic sublayer (may be 0)
   * @param[in]  T         Temperature
   */
  void getLayers

    (Vector&      w,
     Vector&      sy,
     double&      wElastic,
     const double T) const;

 protected:

  virtual ~KinHardeningMaterial();

  virtual idx_t historySize_() const override;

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

  /// Forget the cached sublayers (call when the input changes).
  void invalidateLayers_()
  {
    cacheValid_ = false;
  }

  /// Throws a property error if the weights at T are negative.
  void checkLayers_

    (const Properties& props,
     const char*       name,
     const double      T) const;

 private:

  /// Fill the sublayer cache for temperature T.
  void setLayerTemp_

    (const double T);

 private:

  // Sublayers at cacheTemp_
  bool    cacheValid_;
  double  cacheTemp_;
  Vector  w_;         ///< weights
  Vector  sy_;        ///< yield stresses
  double  wElastic_;  ///< weight of the elastic sublayer

  // work space
  Vector  et_;
  Vector  dev_;
  Vector  str_;
  Vector  s6_;
  Matrix  d6_;
};

#endif
