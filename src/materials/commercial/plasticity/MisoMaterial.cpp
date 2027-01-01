/** @file MisoMaterial.cpp
 *  @brief Implementation of MisoMaterial.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [09 December 2026] First version. (RB)
 */

#include <jem/util/Properties.h>

#include "materials/commercial/plasticity/MisoMaterial.h"

using namespace jem;

//=======================================================================
//   class MisoMaterial
//=======================================================================

MisoMaterial::MisoMaterial

  (const idx_t rank, const Properties& globdat)

    : IsoHardeningMaterial(rank, globdat)
{
  // Without configure(): yield stress 1, perfectly plastic

  Properties props;
  Properties c = props.makeProps("curve0");
  Vector     v(1);

  v = 0.0;
  c.set(CurveTable::STRAIN_PROP, Vector(v.clone()));
  v = 1.0;
  c.set(CurveTable::STRESS_PROP, Vector(v.clone()));

  curves_.configure(props);
  curves_.toPlastic(props, young_);
}

MisoMaterial::~MisoMaterial() {}

//-----------------------------------------------------------------------
//   configure, getConfig, updateConfig
//-----------------------------------------------------------------------

void MisoMaterial::configure

  (const Properties& props, const Properties& globdat)

{
  Super::configure(props, globdat);

  curves_.configure(props);
  curves_.toPlastic(props, young_);

  updateConfig();
}

void MisoMaterial::getConfig

  (const Properties& conf, const Properties& globdat) const

{
  Super::getConfig(conf, globdat);

  curves_.getConfig(conf);
}

void MisoMaterial::updateConfig()
{
  allocHistory_();
}

//-----------------------------------------------------------------------
//   isTempDependent, clone
//-----------------------------------------------------------------------

bool MisoMaterial::isTempDependent() const
{
  return Super::isTempDependent() || curves_.tempCount() > 1;
}

Ref<Material> MisoMaterial::clone() const
{
  return newInstance<MisoMaterial>(*this);
}

//-----------------------------------------------------------------------
//   yieldStress
//-----------------------------------------------------------------------

double MisoMaterial::yieldStress

  (const double p, const double T, double& slope, double& pNext) const

{
  return curves_.eval(p, T, slope, pNext);
}
