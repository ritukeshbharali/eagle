/** @file TempTable.h
 *  @brief A scalar material property as a function of temperature.
 *
 *  This is the eagle counterpart of the ANSYS `MPTEMP` + `MP` (or
 *  `MPDATA`) table:
 *
 *    - between two table temperatures the value is interpolated
 *      linearly;
 *    - outside the temperature range the value is constant, equal to
 *      the value at the nearest end point (as ANSYS does for `MP`).
 *
 *  Input forms (property `name` of a material block):
 *
 *  @code
 *    young = 2.1e5;                                // constant
 *
 *    temps = [20., 200., 400.];                    // shared temperatures
 *    young = [2.1e5, 1.95e5, 1.8e5];               // one value per temp
 *
 *    alpha = { temps  = [20., 600.];               // own temperatures
 *              values = [1.2e-5, 1.45e-5]; };
 *  @endcode
 *
 *  The shared temperature list (`temps`, the ANSYS `MPTEMP`) is passed
 *  to configure() by the material. An array with a single value is a
 *  constant and needs no temperatures.
 *
 *  Updates (when, what and who)
 *     - [08 December 2026] First version. (RB)
 *     - [19 December 2026] interpolation equations in the docstring
 *       (MathJax). (RB)
 */

#ifndef TEMP_TABLE_H
#define TEMP_TABLE_H

#include <jem/base/String.h>
#include <jem/util/Properties.h>
#include <jive/Array.h>

//-----------------------------------------------------------------------
//   class TempTable
//-----------------------------------------------------------------------

/**
 * @brief Piecewise linear function p(T), constant outside its range.
 *
 * With the table values \f$p_i\f$ at the temperatures \f$T_i\f$,
 * \f$i = 1 \ldots n\f$:
 * \f[
 *   p(T) =
 *   \begin{cases}
 *     p_1 & T \le T_1 \\[2pt]
 *     p_i + \dfrac{T - T_i}{T_{i+1} - T_i} \, (p_{i+1} - p_i) & T_i \le T \le T_{i+1} \\[6pt]
 *     p_n & T \ge T_n
 *   \end{cases}
 * \f]
 *
 * The table is shared (not copied) when a TempTable is copied, as for
 * any jem array; it is not changed after configuration.
 */

class TempTable
{
 public:

  static const char* TEMPS_PROP;   ///< "temps": temperatures (sub-block)
  static const char* VALUES_PROP;  ///< "values": values (sub-block)

  /// Constant zero.
  TempTable();

  /// Constant value.
  explicit TempTable

    (const double value);

  /// Make the table a constant.
  void setConstant

    (const double value);

  /**
   * @brief Set the table.
   *
   * The temperatures must be strictly increasing and have the same
   * length as the values (at least one).
   */
  void set

    (const jive::Vector& temps,
     const jive::Vector& values);

  /**
   * @brief Read the property `name` in one of the three input forms.
   *
   * @param props   Material properties
   * @param name    Property name
   * @param temps   Shared temperatures (may be empty)
   * @param lbound  Smallest admissible value
   * @param ubound  Largest admissible value
   *
   * @return `true` if the property was found; otherwise the table is
   *         left unchanged.
   */
  bool configure

    (const jem::util::Properties& props,
     const jem::String&           name,
     const jive::Vector&          temps,
     const double                 lbound,
     const double                 ubound);

  /**
   * @brief Write the table: a number if it is constant, else a
   *        sub-block with `temps` and `values`.
   */
  void getConfig

    (const jem::util::Properties& conf,
     const jem::String&           name) const;

  /// Value at temperature T.
  double eval

    (const double T) const;

  /// Value at temperature T.
  double operator()

    (const double T) const
  {
    return eval(T);
  }

  /// Derivative dp/dT (zero outside the range and for a constant).
  double deriv

    (const double T) const;

  /// Exact integral of p(T) from a to b (constant extrapolation).
  double integral

    (const double a,
     const double b) const;

  /// `true` if the table has a single value.
  bool isConstant() const
  {
    return values_.size() == 1;
  }

  /// Number of table points.
  jem::idx_t size() const
  {
    return values_.size();
  }

  /// Smallest value in the table.
  double minValue() const;

  /// Largest value in the table.
  double maxValue() const;

  /// Table temperatures (empty for a constant).
  const jive::Vector& getTemps() const
  {
    return temps_;
  }

  /// Table values.
  const jive::Vector& getValues() const
  {
    return values_;
  }

 private:

  /// Index i such that temps_[i] <= T < temps_[i+1] (0 <= i <= n-2).
  jem::idx_t findInterval_

    (const double T) const;

  /// Integral of p from temps_[0] to T (T within or beyond the range).
  double primitive_

    (const double T) const;

 private:

  jive::Vector temps_;   ///< strictly increasing (empty for a constant)
  jive::Vector values_;  ///< one value per temperature
};

#endif
