/** @file CurveTable.h
 *  @brief Stress-strain curves at a number of temperatures, for the
 *         multilinear plasticity models (ANSYS `TB,MISO` / `TB,MKIN` /
 *         `TB,PLAS` with `TBTEMP` and `TBPT`).
 *
 *  Input (material block):
 *
 *  @code
 *    curveTemps = [20., 400.];          // TBTEMP; leave out for one curve
 *    strainType = "plastic";            // "plastic" (TB,PLAS) or "total"
 *    curve0 = { strain = [0., 0.002, 0.01]; stress = [250., 280., 300.]; };
 *    curve1 = { strain = [0., 0.004];       stress = [180., 200.];       };
 *  @endcode
 *
 *  There is one block `curve<i>` per temperature. The strains of a
 *  curve are strictly increasing and the stresses non-decreasing.
 *
 *  - `strainType = "plastic"`: the strain is the (equivalent) plastic
 *    strain, and the first point is at zero plastic strain (the yield
 *    stress), as for ANSYS `TB,PLAS`.
 *  - `strainType = "total"`: the strain is the total uniaxial strain, as
 *    for the legacy ANSYS `TB,MISO` / `TB,MKIN`. The first point must lie
 *    on the elastic line, sigma = E(T) eps (within 1e-6 relative).
 *    toPlastic() converts the curves with the Young's modulus at the
 *    temperature of each curve: eps_p = eps - sigma / E(T_i).
 *
 *  After the last point of a curve the stress is constant (perfectly
 *  plastic), as in ANSYS.
 *
 *  Updates (when, what and who)
 *     - [09 December 2026] First version. (RB)
 *     - [19 December 2026] interpolation equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef CURVE_TABLE_H
#define CURVE_TABLE_H

#include <vector>

#include <jem/base/String.h>
#include <jem/util/Properties.h>
#include <jive/Array.h>

#include "materials/commercial/TempTable.h"

//-----------------------------------------------------------------------
//   class CurveTable
//-----------------------------------------------------------------------

/**
 * @brief A family of stress-strain curves, one per temperature.
 *
 * After configure() and toPlastic(), the curves are stored as
 * (plastic strain, stress) points. Points given in total strain are
 * converted with the Young's modulus at the temperature of the curve,
 * \f[
 *   \varepsilon_{p,k} = \varepsilon_k - \frac{\sigma_k}{E(T_i)} .
 * \f]
 * Between the curve temperatures, with
 * \f$\xi = (T - T_i) / (T_{i+1} - T_i)\f$, eval() interpolates the stress
 * at a given plastic strain and curveAt() the points:
 * \f[
 *   \sigma(\varepsilon_p, T) = (1 - \xi) \, \sigma^{(i)}(\varepsilon_p)
 *     + \xi \, \sigma^{(i+1)}(\varepsilon_p) , \qquad
 *   (\varepsilon_{p,k}, \sigma_k)(T) = (1 - \xi) \, (\varepsilon_{p,k}, \sigma_k)^{(i)}
 *     + \xi \, (\varepsilon_{p,k}, \sigma_k)^{(i+1)} .
 * \f]
 */

class CurveTable
{
 public:

  static const char* TEMPS_PROP;        ///< "curveTemps": temperature of each curve (TBTEMP)
  static const char* CURVE_PROP;        ///< "curve": prefix of the curve blocks, curve0, curve1, ...
  static const char* STRAIN_TYPE_PROP;  ///< "strainType": "plastic" or "total"
  static const char* STRAIN_PROP;       ///< "strain": strains of a curve
  static const char* STRESS_PROP;       ///< "stress": stresses of a curve

  CurveTable();

  /**
   * @brief Read the curves; throws a property error for invalid input.
   */
  void configure

    (const jem::util::Properties& props);

  /// Write the curves as they were given.
  void getConfig

    (const jem::util::Properties& conf) const;

  /**
   * @brief Convert the curves to plastic strain (no-op for
   *        `strainType = "plastic"`) and check them.
   *
   * @param props  Material properties (for error messages)
   * @param young  Young's modulus E(T)
   */
  void toPlastic

    (const jem::util::Properties& props,
     const TempTable&             young);

  /// Number of curves (temperatures).
  jem::idx_t tempCount() const
  {
    return (jem::idx_t) stress_.size();
  }

  /// `true` if all curves have the same number of points.
  bool samePointCount() const;

  /// Number of points of curve `it`.
  jem::idx_t pointCount

    (const jem::idx_t it) const
  {
    return stress_[it].size();
  }

  /**
   * @brief Stress at plastic strain p and temperature T.
   *
   * The curves are interpolated linearly in T at the same plastic
   * strain (constant outside the temperature range).
   *
   * @param[in]  p      Plastic strain (>= 0)
   * @param[in]  T      Temperature
   * @param[out] slope  d sigma / d p on the segment that starts at p
   * @param[out] pNext  Next break point after p (a large number if none)
   */
  double eval

    (const double p,
     const double T,
     double&      slope,
     double&      pNext) const;

  /**
   * @brief The curve at temperature T, interpolated point by point
   *        (plastic strain and stress) between the two bracketing
   *        curves. All curves must have the same number of points.
   */
  void curveAt

    (jive::Vector& p,
     jive::Vector& s,
     const double  T) const;

 private:

  /// Bracketing curves i, i+1 and weight s of curve i+1 at T.
  void bracket_

    (jem::idx_t& i,
     double&     s,
     const double T) const;

  /// Stress, slope and next break point of one curve at p.
  double evalCurve_

    (const jem::idx_t it,
     const double     p,
     double&          slope,
     double&          pNext) const;

 private:

  bool                       plasticInput_;  ///< strainType = "plastic"
  jive::Vector               temps_;         ///< curve temperatures
  std::vector<jive::Vector>  inStrain_;      ///< strains as given
  std::vector<jive::Vector>  strainP_;       ///< plastic strains
  std::vector<jive::Vector>  stress_;        ///< stresses
};

#endif
