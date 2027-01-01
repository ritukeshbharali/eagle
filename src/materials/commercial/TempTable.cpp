/** @file TempTable.cpp
 *  @brief Implementation of TempTable.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [08 December 2026] First version. (RB)
 */

#include <jem/base/Error.h>
#include <jem/base/Number.h>
#include <jem/base/rtti.h>
#include <jem/base/array/utilities.h>
#include <jem/util/Dictionary.h>
#include <jem/util/Properties.h>

#include "materials/commercial/TempTable.h"

using namespace jem;
using jem::util::Dictionary;
using jem::util::Properties;
using jive::Vector;

//=======================================================================
//   class TempTable
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char* TempTable::TEMPS_PROP  = "temps";
const char* TempTable::VALUES_PROP = "values";

//-----------------------------------------------------------------------
//   constructors
//-----------------------------------------------------------------------

TempTable::TempTable()
{
  setConstant(0.0);
}

TempTable::TempTable

  (const double value)

{
  setConstant(value);
}

//-----------------------------------------------------------------------
//   setConstant
//-----------------------------------------------------------------------

void TempTable::setConstant

  (const double value)

{
  temps_.resize(0);
  values_.resize(1);
  values_[0] = value;
}

//-----------------------------------------------------------------------
//   set
//-----------------------------------------------------------------------

void TempTable::set

  (const Vector& temps, const Vector& values)

{
  const idx_t n = values.size();

  if (n < 1)
  {
    throw Error(JEM_FUNC, "empty temperature table");
  }

  if (n == 1)
  {
    setConstant(values[0]);
    return;
  }

  if (temps.size() != n)
  {
    throw Error(JEM_FUNC,
                String::format("temperature table: %d temperatures but "
                               "%d values", temps.size(), n));
  }

  for (idx_t i = 1; i < n; i++)
  {
    if (! (temps[i] > temps[i - 1]))
    {
      throw Error(JEM_FUNC,
                  "temperature table: temperatures must be strictly "
                  "increasing");
    }
  }

  temps_.resize(n);
  values_.resize(n);

  temps_  = temps;
  values_ = values;
}

//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

bool TempTable::configure

  (const Properties& props,
   const String&     name,
   const Vector&     temps,
   const double      lbound,
   const double      ubound)

{
  Ref<Object> obj;

  if (! props.find(obj, name))
  {
    return false;
  }

  Vector myTemps;
  Vector myValues;

  if (isInstance<Number>(obj))
  {
    // Form 1: a constant

    myValues.resize(1);
    props.get(myValues[0], name);
  }
  else if (isInstance<Dictionary>(obj))
  {
    // Form 3: a sub-block with its own temperatures

    Properties sub = props.getProps(name);

    sub.get(myValues, VALUES_PROP);

    if (myValues.size() > 1)
    {
      sub.get(myTemps, TEMPS_PROP);
    }
    else
    {
      sub.find(myTemps, TEMPS_PROP);
    }
  }
  else
  {
    // Form 2: an array on the shared temperatures

    props.get(myValues, name);

    if (myValues.size() > 1 && myValues.size() != temps.size())
    {
      props.propertyError(
        name,
        String::format("%d values given, but the shared temperature "
                       "list `temps' has %d entries",
                       myValues.size(), temps.size())
      );
    }

    myTemps.ref(temps);
  }

  if (myValues.size() < 1)
  {
    props.propertyError(name, "empty temperature table");
  }

  if (min(myValues) < lbound || max(myValues) > ubound)
  {
    props.propertyError(
      name,
      String::format("value out of range [%g, %g]", lbound, ubound)
    );
  }

  try
  {
    set(myTemps, myValues);
  }
  catch (const Error& ex)
  {
    props.propertyError(name, ex.what());
  }

  return true;
}

//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------

void TempTable::getConfig

  (const Properties& conf, const String& name) const

{
  if (isConstant())
  {
    conf.set(name, values_[0]);
  }
  else
  {
    Properties sub = conf.makeProps(name);

    sub.set(TEMPS_PROP,  Vector(temps_.clone()));
    sub.set(VALUES_PROP, Vector(values_.clone()));
  }
}

//-----------------------------------------------------------------------
//   eval
//-----------------------------------------------------------------------

double TempTable::eval

  (const double T) const

{
  const idx_t n = values_.size();

  if (n == 1 || T <= temps_[0])
  {
    return values_[0];
  }

  if (T >= temps_[n - 1])
  {
    return values_[n - 1];
  }

  const idx_t  i = findInterval_(T);
  const double s = (T - temps_[i]) / (temps_[i + 1] - temps_[i]);

  return values_[i] + s * (values_[i + 1] - values_[i]);
}

//-----------------------------------------------------------------------
//   deriv
//-----------------------------------------------------------------------

double TempTable::deriv

  (const double T) const

{
  const idx_t n = values_.size();

  if (n == 1 || T < temps_[0] || T >= temps_[n - 1])
  {
    return 0.0;
  }

  const idx_t i = findInterval_(T);

  return (values_[i + 1] - values_[i]) / (temps_[i + 1] - temps_[i]);
}

//-----------------------------------------------------------------------
//   integral
//-----------------------------------------------------------------------

double TempTable::integral

  (const double a, const double b) const

{
  if (isConstant())
  {
    return values_[0] * (b - a);
  }

  return primitive_(b) - primitive_(a);
}

//-----------------------------------------------------------------------
//   minValue, maxValue
//-----------------------------------------------------------------------

double TempTable::minValue() const
{
  return min(values_);
}

double TempTable::maxValue() const
{
  return max(values_);
}

//-----------------------------------------------------------------------
//   findInterval_
//-----------------------------------------------------------------------

idx_t TempTable::findInterval_

  (const double T) const

{
  // Binary search; the tables are short, and this keeps the class
  // free of mutable state (safe to share between threads).

  idx_t lo = 0;
  idx_t hi = temps_.size() - 1;

  while (hi - lo > 1)
  {
    const idx_t mid = (lo + hi) / 2;

    if (T < temps_[mid])
    {
      hi = mid;
    }
    else
    {
      lo = mid;
    }
  }

  return lo;
}

//-----------------------------------------------------------------------
//   primitive_
//-----------------------------------------------------------------------

double TempTable::primitive_

  (const double T) const

{
  const idx_t n = values_.size();

  // Below the range: constant extrapolation (negative area).

  if (T <= temps_[0])
  {
    return values_[0] * (T - temps_[0]);
  }

  double sum = 0.0;

  // Whole intervals (trapezoidal rule is exact for a linear p).

  for (idx_t i = 0; i < n - 1; i++)
  {
    const double t0 = temps_[i];
    const double t1 = temps_[i + 1];

    if (T >= t1)
    {
      sum += 0.5 * (values_[i] + values_[i + 1]) * (t1 - t0);
    }
    else
    {
      // Partial interval

      const double pT = eval(T);

      sum += 0.5 * (values_[i] + pT) * (T - t0);

      return sum;
    }
  }

  // Above the range: constant extrapolation.

  sum += values_[n - 1] * (T - temps_[n - 1]);

  return sum;
}
