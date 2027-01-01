/** @file CurveTable.cpp
 *  @brief Implementation of CurveTable.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [09 December 2026] First version. (RB)
 */

#include <cmath>

#include <jem/base/Error.h>
#include <jem/base/limits.h>
#include <jem/util/Properties.h>

#include "materials/commercial/plasticity/CurveTable.h"

using namespace jem;
using jem::util::Properties;
using jive::Vector;

//=======================================================================
//   class CurveTable
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char* CurveTable::TEMPS_PROP       = "curveTemps";
const char* CurveTable::CURVE_PROP       = "curve";
const char* CurveTable::STRAIN_TYPE_PROP = "strainType";
const char* CurveTable::STRAIN_PROP      = "strain";
const char* CurveTable::STRESS_PROP      = "stress";

//-----------------------------------------------------------------------
//   constructor
//-----------------------------------------------------------------------

CurveTable::CurveTable() : plasticInput_(true)
{}

//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

void CurveTable::configure

  (const Properties& props)

{
  // Strain measure

  String type = "plastic";

  props.find(type, STRAIN_TYPE_PROP);

  if      (type == "plastic")
  {
    plasticInput_ = true;
  }
  else if (type == "total")
  {
    plasticInput_ = false;
  }
  else
  {
    props.propertyError(STRAIN_TYPE_PROP,
                        "invalid type: " + type +
                        " (should be plastic or total)");
  }

  // Curve temperatures; one curve without them

  idx_t ncurve = 1;

  temps_.resize(0);

  if (props.find(temps_, TEMPS_PROP))
  {
    ncurve = temps_.size();

    if (ncurve < 1)
    {
      props.propertyError(TEMPS_PROP, "empty list of temperatures");
    }

    for (idx_t i = 1; i < ncurve; i++)
    {
      if (! (temps_[i] > temps_[i - 1]))
      {
        props.propertyError(TEMPS_PROP,
                            "temperatures must be strictly increasing");
      }
    }
  }

  // jem arrays assign element by element (equal sizes), so the vectors
  // are rebuilt rather than assigned.

  inStrain_.clear();
  strainP_ .clear();
  stress_  .clear();

  inStrain_.resize(ncurve);
  strainP_ .resize(ncurve);
  stress_  .resize(ncurve);

  for (idx_t it = 0; it < ncurve; it++)
  {
    const String name = CURVE_PROP + String(it);

    if (! props.contains(name))
    {
      props.propertyError(
        name,
        String::format("missing: one curve block is needed per "
                       "temperature (%d)", ncurve)
      );
    }

    Properties cprops = props.getProps(name);

    Vector eps, sig;

    cprops.get(eps, STRAIN_PROP);
    cprops.get(sig, STRESS_PROP);

    if (eps.size() < 1 || eps.size() != sig.size())
    {
      cprops.propertyError(
        STRESS_PROP,
        String::format("%d strains and %d stresses (need the same "
                       "number, at least one)", eps.size(), sig.size())
      );
    }

    if (sig[0] <= 0.0)
    {
      cprops.propertyError(STRESS_PROP,
                           "the first stress (yield) must be positive");
    }

    for (idx_t j = 1; j < eps.size(); j++)
    {
      if (! (eps[j] > eps[j - 1]))
      {
        cprops.propertyError(STRAIN_PROP,
                             "strains must be strictly increasing");
      }

      if (sig[j] < sig[j - 1])
      {
        cprops.propertyError(STRESS_PROP,
                             "stresses must not decrease");
      }
    }

    if (plasticInput_ && eps[0] != 0.0)
    {
      cprops.propertyError(STRAIN_PROP,
                           "the first plastic strain must be 0");
    }

    inStrain_[it].ref(eps);
    stress_  [it].ref(sig);
    strainP_ [it].ref(eps);
  }

  // Extra curve blocks are most likely an input error

  if (props.contains(CURVE_PROP + String(ncurve)))
  {
    props.propertyError(
      CURVE_PROP + String(ncurve),
      String::format("%d curves are given but only %d temperatures",
                     ncurve + 1, ncurve)
    );
  }
}

//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------

void CurveTable::getConfig

  (const Properties& conf) const

{
  conf.set(STRAIN_TYPE_PROP, plasticInput_ ? "plastic" : "total");

  if (temps_.size() > 0)
  {
    conf.set(TEMPS_PROP, Vector(temps_.clone()));
  }

  for (idx_t it = 0; it < tempCount(); it++)
  {
    Properties c = conf.makeProps(CURVE_PROP + String(it));

    c.set(STRAIN_PROP, Vector(inStrain_[it].clone()));
    c.set(STRESS_PROP, Vector(stress_  [it].clone()));
  }
}

//-----------------------------------------------------------------------
//   toPlastic
//-----------------------------------------------------------------------

void CurveTable::toPlastic

  (const Properties& props, const TempTable& young)

{
  for (idx_t it = 0; it < tempCount(); it++)
  {
    if (plasticInput_)
    {
      strainP_[it].ref(inStrain_[it]);
      continue;
    }

    const double T   = temps_.size() > 0 ? temps_[it] : 0.0;
    const double e   = young.eval(T);
    const Vector eps = inStrain_[it];
    const Vector sig = stress_  [it];
    const idx_t  n   = eps.size();

    const String name = CURVE_PROP + String(it);

    // The first point is the yield point on the elastic line.

    if (std::abs(eps[0] * e - sig[0]) > 1.0e-6 * sig[0])
    {
      props.propertyError(
        name,
        String::format("the first point (%g, %g) is not on the elastic "
                       "line: E(T) * strain = %g", eps[0], sig[0],
                       eps[0] * e)
      );
    }

    Vector ep(n);

    ep[0] = 0.0;

    for (idx_t j = 1; j < n; j++)
    {
      ep[j] = eps[j] - sig[j] / e;

      if (! (ep[j] > ep[j - 1]))
      {
        props.propertyError(
          name,
          String::format("the slope of segment %d is not smaller "
                         "than E(T) = %g", j, e)
        );
      }
    }

    strainP_[it].ref(ep);
  }
}

//-----------------------------------------------------------------------
//   samePointCount
//-----------------------------------------------------------------------

bool CurveTable::samePointCount() const
{
  for (idx_t it = 1; it < tempCount(); it++)
  {
    if (stress_[it].size() != stress_[0].size())
    {
      return false;
    }
  }

  return true;
}

//-----------------------------------------------------------------------
//   eval
//-----------------------------------------------------------------------

double CurveTable::eval

  (const double p, const double T, double& slope, double& pNext) const

{
  idx_t  i;
  double s;

  bracket_(i, s, T);

  if (s == 0.0)
  {
    return evalCurve_(i, p, slope, pNext);
  }

  double slope1, slope2, next1, next2;

  const double s1 = evalCurve_(i,     p, slope1, next1);
  const double s2 = evalCurve_(i + 1, p, slope2, next2);

  slope = (1.0 - s) * slope1 + s * slope2;
  pNext = next1 < next2 ? next1 : next2;

  return (1.0 - s) * s1 + s * s2;
}

//-----------------------------------------------------------------------
//   curveAt
//-----------------------------------------------------------------------

void CurveTable::curveAt

  (Vector& p, Vector& sv, const double T) const

{
  idx_t  i;
  double s;

  bracket_(i, s, T);

  const idx_t n = stress_[i].size();

  p .resize(n);
  sv.resize(n);

  if (s == 0.0)
  {
    p  = strainP_[i];
    sv = stress_ [i];
    return;
  }

  for (idx_t j = 0; j < n; j++)
  {
    p [j] = (1.0 - s) * strainP_[i][j] + s * strainP_[i + 1][j];
    sv[j] = (1.0 - s) * stress_ [i][j] + s * stress_ [i + 1][j];
  }
}

//-----------------------------------------------------------------------
//   bracket_
//-----------------------------------------------------------------------

void CurveTable::bracket_

  (idx_t& i, double& s, const double T) const

{
  const idx_t n = tempCount();

  i = 0;
  s = 0.0;

  if (n == 1 || T <= temps_[0])
  {
    return;
  }

  if (T >= temps_[n - 1])
  {
    i = n - 1;
    return;
  }

  while (T >= temps_[i + 1])
  {
    i++;
  }

  s = (T - temps_[i]) / (temps_[i + 1] - temps_[i]);
}

//-----------------------------------------------------------------------
//   evalCurve_
//-----------------------------------------------------------------------

double CurveTable::evalCurve_

  (const idx_t it, const double p, double& slope, double& pNext) const

{
  const Vector& ep  = strainP_[it];
  const Vector& sig = stress_ [it];
  const idx_t   n   = sig.size();

  // Beyond the last point: perfectly plastic

  if (p >= ep[n - 1])
  {
    slope = 0.0;
    pNext = jem::maxOf(pNext);

    return sig[n - 1];
  }

  idx_t j = 0;

  while (p >= ep[j + 1])
  {
    j++;
  }

  slope = (sig[j + 1] - sig[j]) / (ep[j + 1] - ep[j]);
  pNext = ep[j + 1];

  return sig[j] + slope * (p - ep[j]);
}
