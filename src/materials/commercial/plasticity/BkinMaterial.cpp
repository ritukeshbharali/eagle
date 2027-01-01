/** @file BkinMaterial.cpp
 *  @brief Implementation of BkinMaterial.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [09 December 2026] First version. (RB)
 */

#include <jem/base/limits.h>
#include <jem/util/Properties.h>

#include "materials/commercial/plasticity/BisoMaterial.h"
#include "materials/commercial/plasticity/BkinMaterial.h"

using namespace jem;

//=======================================================================
//   class BkinMaterial
//=======================================================================

const char* BkinMaterial::YIELD_PROP   = "yieldStress";
const char* BkinMaterial::TANGENT_PROP = "tangentModulus";

BkinMaterial::BkinMaterial

  (const idx_t rank, const Properties& globdat)

    : KinHardeningMaterial(rank, globdat),
      yield_(1.0),
      tangent_(0.0)
{}

BkinMaterial::~BkinMaterial() {}

//-----------------------------------------------------------------------
//   configure, getConfig, updateConfig
//-----------------------------------------------------------------------

void BkinMaterial::configure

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

void BkinMaterial::getConfig

  (const Properties& conf, const Properties& globdat) const

{
  Super::getConfig(conf, globdat);

  yield_  .getConfig(conf, YIELD_PROP);
  tangent_.getConfig(conf, TANGENT_PROP);
}

void BkinMaterial::updateConfig()
{
  invalidateLayers_();
  allocHistory_();
}

//-----------------------------------------------------------------------
//   isTempDependent, clone, layerCount
//-----------------------------------------------------------------------

bool BkinMaterial::isTempDependent() const
{
  return Super::isTempDependent() || ! yield_.isConstant() ||
         ! tangent_.isConstant();
}

Ref<Material> BkinMaterial::clone() const
{
  return newInstance<BkinMaterial>(*this);
}

idx_t BkinMaterial::layerCount() const
{
  return 1;
}

//-----------------------------------------------------------------------
//   getCurve
//-----------------------------------------------------------------------

void BkinMaterial::getCurve

  (Vector& eps, Vector& sig, double& finalSlope, const double T) const

{
  const double sy = yield_.eval(T);

  eps.resize(1);
  sig.resize(1);

  eps[0]     = sy / young_.eval(T);
  sig[0]     = sy;
  finalSlope = tangent_.eval(T);
}
