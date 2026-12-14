/** @file TDepMaterial.cpp
 *  @brief Implementation of TDepMaterial.
 *
 *  Updates (when, what and who)
 *     - [08 December 2026] First version. (RB)
 */

#include <jem/base/Error.h>
#include <jem/base/array/operators.h>
#include <jem/base/limits.h>
#include <jem/util/Properties.h>

#include "materials/commercial/TDepMaterial.h"
#include "util/Constants.h"

using namespace jem;

//=======================================================================
//   class TDepMaterial
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char* TDepMaterial::TEMPS_PROP         = "temps";
const char* TDepMaterial::TREF_PROP          = "tref";
const char* TDepMaterial::ALPHA_PROP         = "alpha";
const char* TDepMaterial::ALPHA_TYPE_PROP    = "alphaType";
const char* TDepMaterial::ALPHA_DEFTEMP_PROP = "alphaDefTemp";

//-----------------------------------------------------------------------
//   constructor and destructor
//-----------------------------------------------------------------------

TDepMaterial::TDepMaterial

  (const idx_t       rank,
   const Properties& globdat,
   const Kinematics  kinematics)

    : Material(rank, globdat, kinematics),
      tref_(0.0),
      rhoTable_(0.0),
      hasAlpha_(false),
      alphaType_(SECANT),
      alpha_(0.0),
      alphaDefTemp_(0.0)
{}

TDepMaterial::TDepMaterial

  (const TDepMaterial& rhs)

    : Material(rhs),
      temps_(rhs.temps_),
      tref_(rhs.tref_),
      rhoTable_(rhs.rhoTable_),
      hasAlpha_(rhs.hasAlpha_),
      alphaType_(rhs.alphaType_),
      alpha_(rhs.alpha_),
      alphaDefTemp_(rhs.alphaDefTemp_)
{
  // mech0_ and mech_ start empty: update() sizes them on first use.
}

TDepMaterial::~TDepMaterial() {}

//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

void TDepMaterial::configure

  (const Properties& props, const Properties& globdat)

{
  using jem::maxOf;

  // Material::configure() reads `rho` as a number. It is read here as
  // a table instead, so the base class gets a copy without it.

  {
    Properties baseProps = props.clone();

    baseProps.erase(RHO_PROP);

    Material::configure(baseProps, globdat);
  }

  // Shared temperatures (MPTEMP)

  if (props.find(temps_, TEMPS_PROP))
  {
    for (idx_t i = 1; i < temps_.size(); i++)
    {
      if (! (temps_[i] > temps_[i - 1]))
      {
        props.propertyError(TEMPS_PROP,
                            "temperatures must be strictly increasing");
      }
    }
  }

  // Reference temperature (TREF / MP,REFT)

  props.find(tref_, TREF_PROP);

  // Density (MP,DENS)

  readTable(rhoTable_, props, RHO_PROP, 0.0, maxOf(0.0));

  rho_ = rhoTable_.eval(tref_);

  // Thermal expansion (MP,ALPX / CTEX / THSX)

  String type;

  if (props.find(type, ALPHA_TYPE_PROP))
  {
    if      (type == "secant")
    {
      alphaType_ = SECANT;
    }
    else if (type == "instantaneous")
    {
      alphaType_ = INSTANTANEOUS;
    }
    else if (type == "strain")
    {
      alphaType_ = THERMAL_STRAIN;
    }
    else
    {
      props.propertyError(
        ALPHA_TYPE_PROP,
        "invalid type: " + type +
        " (should be secant, instantaneous or strain)"
      );
    }
  }

  hasAlpha_ = readTable(alpha_, props, ALPHA_PROP,
                        -maxOf(0.0), maxOf(0.0));

  alphaDefTemp_ = tref_;

  if (props.find(alphaDefTemp_, ALPHA_DEFTEMP_PROP) &&
      alphaType_ != SECANT)
  {
    props.propertyError(ALPHA_DEFTEMP_PROP,
                        "only used with alphaType = \"secant\"");
  }
}

//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------

void TDepMaterial::getConfig

  (const Properties& conf, const Properties& globdat) const

{
  Material::getConfig(conf, globdat);

  if (temps_.size() > 0)
  {
    conf.set(TEMPS_PROP, Vector(temps_.clone()));
  }

  conf.set(TREF_PROP, tref_);

  rhoTable_.getConfig(conf, RHO_PROP);

  if (hasAlpha_)
  {
    alpha_.getConfig(conf, ALPHA_PROP);
    conf.set(ALPHA_TYPE_PROP, alphaTypeName_(alphaType_));

    if (alphaType_ == SECANT)
    {
      conf.set(ALPHA_DEFTEMP_PROP, alphaDefTemp_);
    }
  }
}

//-----------------------------------------------------------------------
//   update
//-----------------------------------------------------------------------

void TDepMaterial::update

  (Vector&       stress,
   Matrix&       stiff,
   const Vector& strain0,
   const Vector& strain,
   const double& time0,
   const double& time,
   const double& temp0,
   const double& temp,
   const idx_t   ipoint)

{
  // No thermal expansion: the strain is the mechanical strain.

  if (! hasAlpha_)
  {
    updateMech(stress, stiff, strain0, strain,
               time0, time, temp0, temp, ipoint);
    return;
  }

  const idx_t n = strain.size();

  if (mech_.size() != n)
  {
    mech_ .resize(n);
    mech0_.resize(n);
  }

  const double eth0 = thermalStrain(temp0);
  const double eth  = thermalStrain(temp);

  if (! isLargeStrain())
  {
    // Additive split: eps_mech = eps - eps_th

    const idx_t nn = normalCount_();

    mech0_ = strain0;
    mech_  = strain;

    for (idx_t i = 0; i < nn; i++)
    {
      mech0_[i] -= eth0;
      mech_ [i] -= eth;
    }

    updateMech(stress, stiff, mech0_, mech_,
               time0, time, temp0, temp, ipoint);
  }
  else
  {
    // Multiplicative split F = theta Fm

    const double theta0 = 1.0 + eth0;
    const double theta  = 1.0 + eth;

    if (theta <= 0.0 || theta0 <= 0.0)
    {
      throw Error(JEM_FUNC,
                  String::format("thermal stretch %g is not positive",
                                 theta <= 0.0 ? theta : theta0));
    }

    toMechGreen_(mech0_, strain0, theta0);
    toMechGreen_(mech_,  strain,  theta);

    updateMech(stress, stiff, mech0_, mech_,
               time0, time, temp0, temp, ipoint);

    // S = theta S_m,  dS/dE = theta (dS_m/dEm) (dEm/dE) = dS_m/dEm / theta

    stress *= theta;
    stiff  *= 1.0 / theta;
  }
}

//-----------------------------------------------------------------------
//   isTempDependent
//-----------------------------------------------------------------------

bool TDepMaterial::isTempDependent() const
{
  return hasAlpha_ || ! rhoTable_.isConstant();
}

//-----------------------------------------------------------------------
//   thermalStrain
//-----------------------------------------------------------------------

double TDepMaterial::thermalStrain

  (const double T) const

{
  if (! hasAlpha_)
  {
    return 0.0;
  }

  return thermalFunc_(T) - thermalFunc_(tref_);
}

//-----------------------------------------------------------------------
//   getThermalStrain
//-----------------------------------------------------------------------

void TDepMaterial::getThermalStrain

  (Vector& epsTh, const double T) const

{
  const idx_t  n   = strainCount();
  const idx_t  nn  = normalCount_();
  const double eth = thermalStrain(T);

  epsTh.resize(n);
  epsTh = 0.0;

  for (idx_t i = 0; i < nn; i++)
  {
    epsTh[i] = eth;
  }
}

//-----------------------------------------------------------------------
//   readTable
//-----------------------------------------------------------------------

bool TDepMaterial::readTable

  (TempTable&        table,
   const Properties& props,
   const String&     name,
   const double      lbound,
   const double      ubound) const

{
  return table.configure(props, name, temps_, lbound, ubound);
}

//-----------------------------------------------------------------------
//   thermalFunc_
//-----------------------------------------------------------------------

double TDepMaterial::thermalFunc_

  (const double T) const

{
  switch (alphaType_)
  {
  case INSTANTANEOUS:

    // th(T) = integral of alpha from tref to T; th(tref) = 0.

    return alpha_.integral(tref_, T);

  case THERMAL_STRAIN:

    return alpha_.eval(T);

  default:

    // Secant alpha measured from alphaDefTemp (MPAMOD). With
    // alphaDefTemp = tref this gives alpha(T) (T - tref).

    return alpha_.eval(T) * (T - alphaDefTemp_);
  }
}

//-----------------------------------------------------------------------
//   toMechGreen_
//-----------------------------------------------------------------------

void TDepMaterial::toMechGreen_

  (Vector& em, const Vector& e, const double theta) const

{
  // Em = (C / theta^2 - I) / 2 = E / theta^2 + (1 / theta^2 - 1) / 2 I
  // The shear components (engineering) are only scaled.

  const idx_t  nn = normalCount_();
  const double a  = 1.0 / (theta * theta);
  const double b  = 0.5 * (a - 1.0);

  em  = e;
  em *= a;

  for (idx_t i = 0; i < nn; i++)
  {
    em[i] += b;
  }
}

//-----------------------------------------------------------------------
//   normalCount_
//-----------------------------------------------------------------------

idx_t TDepMaterial::normalCount_() const
{
  if (rank_ == 1)
  {
    return 1;
  }

  if (rank_ == 2)
  {
    // {xx, yy, zz, xy}: zz is out-of-plane (plane strain) or the
    // hoop component (axisymmetric). In plane stress eps_zz is not
    // part of the strain vector the model computes.

    return state_ == PlaneStress ? 2 : 3;
  }

  return 3;
}

//-----------------------------------------------------------------------
//   alphaTypeName_
//-----------------------------------------------------------------------

const char* TDepMaterial::alphaTypeName_

  (const AlphaType type)

{
  switch (type)
  {
  case INSTANTANEOUS:
    return "instantaneous";

  case THERMAL_STRAIN:
    return "strain";

  default:
    return "secant";
  }
}
