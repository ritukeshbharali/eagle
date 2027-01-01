/** @file BisoMaterial.cpp
 *  @brief Implementation of BisoMaterial.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [09 December 2026] First version. (RB)
 */

#include <jem/base/limits.h>
#include <jem/util/Properties.h>

#include "materials/commercial/plasticity/BisoMaterial.h"

using namespace jem;

//=======================================================================
//   class BisoMaterial
//=======================================================================

const char* BisoMaterial::YIELD_PROP   = "yieldStress";
const char* BisoMaterial::TANGENT_PROP = "tangentModulus";

BisoMaterial::BisoMaterial

  (const idx_t rank, const Properties& globdat)

    : IsoHardeningMaterial(rank, globdat),
      yield_(1.0),
      tangent_(0.0)
{}

BisoMaterial::~BisoMaterial() {}

//-----------------------------------------------------------------------
//   configure, getConfig, updateConfig
//-----------------------------------------------------------------------

void BisoMaterial::configure

  (const Properties& props, const Properties& globdat)

{
  using jem::maxOf;

  Super::configure(props, globdat);

  if (! readTable(yield_, props, YIELD_PROP, 0.0, maxOf(0.0)))
  {
    props.propertyError(YIELD_PROP, "missing");
  }

  if (yield_.minValue() <= 0.0)
  {
    props.propertyError(YIELD_PROP, "must be positive");
  }

  if (! readTable(tangent_, props, TANGENT_PROP, 0.0, maxOf(0.0)))
  {
    props.propertyError(TANGENT_PROP, "missing");
  }

  checkTangentModulus(props, TANGENT_PROP, tangent_, young_);

  updateConfig();
}

void BisoMaterial::getConfig

  (const Properties& conf, const Properties& globdat) const

{
  Super::getConfig(conf, globdat);

  yield_  .getConfig(conf, YIELD_PROP);
  tangent_.getConfig(conf, TANGENT_PROP);
}

void BisoMaterial::updateConfig()
{
  allocHistory_();
}

//-----------------------------------------------------------------------
//   isTempDependent, clone
//-----------------------------------------------------------------------

bool BisoMaterial::isTempDependent() const
{
  return Super::isTempDependent() || ! yield_.isConstant() ||
         ! tangent_.isConstant();
}

Ref<Material> BisoMaterial::clone() const
{
  return newInstance<BisoMaterial>(*this);
}

//-----------------------------------------------------------------------
//   yieldStress
//-----------------------------------------------------------------------

double BisoMaterial::yieldStress

  (const double p, const double T, double& slope, double& pNext) const

{
  const double e  = young_  .eval(T);
  const double et = tangent_.eval(T);

  slope = e * et / (e - et);
  pNext = jem::maxOf(pNext);

  return yield_.eval(T) + slope * p;
}

//=======================================================================
//   related functions
//=======================================================================

void checkTangentModulus

  (const Properties& props,
   const char*       name,
   const TempTable&  tangent,
   const TempTable&  young)

{
  // Check at the table temperatures of both tables (and at any
  // temperature if both are constant).

  Vector temps[2] = { tangent.getTemps(), young.getTemps() };

  bool checked = false;

  for (int k = 0; k < 2; k++)
  {
    for (idx_t i = 0; i < temps[k].size(); i++)
    {
      const double T = temps[k][i];

      checked = true;

      if (! (tangent.eval(T) < young.eval(T)))
      {
        props.propertyError(
          name,
          String::format("the tangent modulus (%g) must be smaller "
                         "than the Young's modulus (%g) at T = %g",
                         tangent.eval(T), young.eval(T), T)
        );
      }
    }
  }

  if (! checked && ! (tangent.eval(0.0) < young.eval(0.0)))
  {
    props.propertyError(
      name,
      String::format("the tangent modulus (%g) must be smaller than the "
                     "Young's modulus (%g)",
                     tangent.eval(0.0), young.eval(0.0))
    );
  }
}
