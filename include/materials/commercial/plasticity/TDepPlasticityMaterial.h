/** @file TDepPlasticityMaterial.h
 *  @brief Base class of the temperature-dependent rate-independent
 *         von Mises (J2) plasticity materials (BISO, MISO, BKIN, MKIN).
 *
 *  TDepPlasticityMaterial adds to TDepMaterial what the plasticity
 *  models share:
 *
 *  - the isotropic elastic properties `young` E(T) and `poisson` nu(T)
 *    (TempTables, as in TDepHooke) and `area` (1D);
 *  - storage of the history variables per material point, with a
 *    committed (last converged step) and a current copy;
 *  - conversion between the Voigt vectors of the models and the
 *    6-component tensor form used by the return mapping.
 *
 *  The stress is the total form sigma = D(T) (eps - eps_th - eps_p):
 *  the trial stress of a step uses the elastic constants at
 *  the current temperature and the plastic strain of the last converged
 *  step. update() always starts from the committed history, so it can be
 *  called any number of times in a step.
 *
 *  Supported: 1D (uniaxial stress, scalar return mapping), 2D plane
 *  strain and axisymmetric, 3D. 2D plane stress is rejected.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [09 December 2026] First version. (RB)
 *     - [19 December 2026] material law equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef TDEP_PLASTICITY_MATERIAL_H
#define TDEP_PLASTICITY_MATERIAL_H

#include "materials/commercial/TDepMaterial.h"

//-----------------------------------------------------------------------
//   class TDepPlasticityMaterial
//-----------------------------------------------------------------------

/**
 * @brief Base class of the temperature-dependent J2 plasticity
 *        materials (SMALL_STRAIN).
 *
 * Derived classes implement updateMech(), historySize_() and clone(),
 * and call configure()/getConfig() of this class from their own.
 *
 * @par Material law
 * \f[
 *   \boldsymbol{\sigma} = \mathbb{D}(T) : \left( \boldsymbol{\varepsilon}
 *     - \boldsymbol{\varepsilon}_{th}(T) - \boldsymbol{\varepsilon}_p \right)
 *   = K \, \mathrm{tr}(\boldsymbol{\varepsilon}_m) \, \boldsymbol{I}
 *     + 2 G \left( \boldsymbol{e}_m - \boldsymbol{\varepsilon}_p \right) , \qquad
 *   \mathrm{tr}(\boldsymbol{\varepsilon}_p) = 0 ,
 * \f]
 * with \f$\boldsymbol{\varepsilon}_m = \boldsymbol{\varepsilon} - \boldsymbol{\varepsilon}_{th}\f$
 * the mechanical strain, \f$\boldsymbol{e}_m\f$ its deviator,
 * \f$K(T) = E / (3 (1 - 2\nu))\f$ and \f$G(T) = E / (2 (1 + \nu))\f$. The
 * plastic flow is associative with the von Mises stress \f$q\f$:
 * \f[
 *   q = \sqrt{\tfrac{3}{2} \, \boldsymbol{s} : \boldsymbol{s}} , \qquad
 *   \dot{\boldsymbol{\varepsilon}}_p = \dot{\gamma} \, \frac{3}{2} \, \frac{\boldsymbol{s}}{q} , \qquad
 *   \dot{\gamma} \ge 0 , \quad f \le 0 , \quad \dot{\gamma} f = 0 ,
 * \f]
 * with \f$\boldsymbol{s}\f$ the deviatoric stress. The yield function
 * \f$f\f$ is given by the derived class; with the sublayer model of
 * KinHardeningMaterial there is one plastic strain, and one such set of
 * equations, per sublayer.
 *
 * Internally the strains are 6-component tensor vectors
 * {xx, yy, zz, xy, yz, zx} with tensor (not engineering) shear
 * components. The tangent is returned in the Voigt form of Material
 * (engineering shear strains).
 */

class TDepPlasticityMaterial : public TDepMaterial
{
 public:

  typedef TDepPlasticityMaterial Self;   ///< This class
  typedef TDepMaterial           Super;  ///< Base class

  static const char* YOUNG_PROP;    ///< "young": Young's modulus E(T)
  static const char* POISSON_PROP;  ///< "poisson": Poisson's ratio nu(T), in (-1, 0.5)
  static const char* AREA_PROP;     ///< "area": cross-section area (1D only)

  /**
   * @brief Constructor; E = 1, nu = 0, area = 1.
   *
   * @param rank     Spatial dimension (1, 2 or 3)
   * @param globdat  Global data container
   */
  explicit TDepPlasticityMaterial

    (const idx_t rank, const Properties& globdat);

  /// Copy constructor; the copy gets its own history.
  TDepPlasticityMaterial

    (const TDepPlasticityMaterial& rhs);

  /// Reads the TDepMaterial properties, `young`, `poisson`, `area`.
  virtual void configure

    (const Properties& props, const Properties& globdat) override;

  virtual void getConfig

    (const Properties& conf, const Properties& globdat) const override;

  virtual bool isTempDependent() const override;

  /// Allocate the history of `npoints` material points (all zero).
  virtual void allocPoints

    (const idx_t npoints) override;

  virtual idx_t pointCount() const override;

  /// Accept the current history (end of a converged step).
  virtual void commit() override;

  /// Return to the history of the last converged step.
  virtual void cancel() override;

  /// `true` if the point flows plastically in the current iteration.
  virtual bool isLoading

    (const idx_t ipoint) const override;

  /// `true` if the point flowed plastically in the last converged step.
  virtual bool wasLoading

    (const idx_t ipoint) const override;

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

  /// Current history of a point (historySize_() values; a copy).
  Vector getHistory

    (const idx_t ipoint) const;

 protected:

  virtual ~TDepPlasticityMaterial();

  /// Number of history variables per material point.
  virtual idx_t historySize_() const = 0;

  /// (Re)allocate the history for the current historySize_().
  void allocHistory_();

  /// Throws if `ipoint` has no history.
  void checkPoint_

    (const idx_t ipoint) const;

  /// Bulk modulus, shear modulus and Young's modulus at T.
  void elastic_

    (double&      k,
     double&      g,
     double&      e,
     const double T) const;

  /// Strain vector (Voigt, strainCount()) to 6-component tensor form.
  void toTensor_

    (Vector&       et,
     const Vector& strain) const;

  /// 6-component stress and 6 x 6 Voigt tangent to strainCount() form.
  void fromFull_

    (Vector&       stress,
     Matrix&       stiff,
     const Vector& s6,
     const Matrix& d6) const;

  /// Deviator of a 6-component tensor vector; returns the trace.
  static double deviator_

    (Vector&       dev,
     const Vector& t);

  /// Norm sqrt(t : t) of a 6-component symmetric tensor vector.
  static double norm_

    (const Vector& t);

  /// d6 += c * I_dev (Voigt form, engineering shear strains).
  static void addIdev_

    (Matrix&      d6,
     const double c);

  /// d6 += c * n (x) n, n a 6-component tensor vector (Voigt form).
  static void addDyad_

    (Matrix&       d6,
     const Vector& n,
     const double  c);

  /// d6 += c * 1 (x) 1.
  static void addVol_

    (Matrix&      d6,
     const double c);

 protected:

  TempTable   young_;      ///< Young's modulus E(T)
  TempTable   poisson_;    ///< Poisson's ratio nu(T)
  double      area_;       ///< Cross-section area (1D only)

  idx_t       npoints_;    ///< Number of material points
  Matrix      hist0_;      ///< History, last converged step (size x npoints)
  Matrix      hist_;       ///< History, current iteration
  BoolVector  loading0_;   ///< Plastic flow, last converged step
  BoolVector  loading_;    ///< Plastic flow, current iteration
};

#endif
