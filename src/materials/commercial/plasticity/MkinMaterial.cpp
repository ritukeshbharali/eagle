/** @file MkinMaterial.cpp
 *  @brief Implementation of MkinMaterial.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [09 December 2026] First version. (RB)
 */

#include <jem/util/Properties.h>

#include "materials/commercial/plasticity/MkinMaterial.h"

using namespace jem;

//=======================================================================
//   class MkinMaterial
//=======================================================================

MkinMaterial::MkinMaterial

  (const idx_t rank, const Properties& globdat)

    : KinHardeningMaterial(rank, globdat)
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

MkinMaterial::~MkinMaterial() {}

//-----------------------------------------------------------------------
//   configure, getConfig, updateConfig
//-----------------------------------------------------------------------

void MkinMaterial::configure

  (const Properties& props, const Properties& globdat)

{
  Super::configure(props, globdat);

  curves_.configure(props);
  curves_.toPlastic(props, young_);

  if (! curves_.samePointCount())
  {
    props.propertyError(
      CurveTable::CURVE_PROP + String(0),
      "all curves of MKIN must have the same number of points "
      "(one per sublayer)"
    );
  }

  // Check the sublayers at the curve and elastic table temperatures

  Vector temps;

  if (props.find(temps, CurveTable::TEMPS_PROP))
  {
    for (idx_t i = 0; i < temps.size(); i++)
    {
      checkLayers_(props, CurveTable::TEMPS_PROP, temps[i]);
    }
  }

  for (idx_t i = 0; i < young_.getTemps().size(); i++)
  {
    checkLayers_(props, YOUNG_PROP, young_.getTemps()[i]);
  }

  checkLayers_(props, "curve0", tref_);

  updateConfig();
}

void MkinMaterial::getConfig

  (const Properties& conf, const Properties& globdat) const

{
  Super::getConfig(conf, globdat);

  curves_.getConfig(conf);
}

void MkinMaterial::updateConfig()
{
  invalidateLayers_();
  allocHistory_();
}

//-----------------------------------------------------------------------
//   isTempDependent, clone, layerCount
//-----------------------------------------------------------------------

bool MkinMaterial::isTempDependent() const
{
  return Super::isTempDependent() || curves_.tempCount() > 1;
}

Ref<Material> MkinMaterial::clone() const
{
  return newInstance<MkinMaterial>(*this);
}

idx_t MkinMaterial::layerCount() const
{
  return curves_.pointCount(0);
}

//-----------------------------------------------------------------------
//   getCurve
//-----------------------------------------------------------------------

void MkinMaterial::getCurve

  (Vector& eps, Vector& sig, double& finalSlope, const double T) const

{
  Vector p;

  curves_.curveAt(p, sig, T);

  const double e = young_.eval(T);

  eps.resize(p.size());

  for (idx_t i = 0; i < p.size(); i++)
  {
    eps[i] = p[i] + sig[i] / e;
  }

  finalSlope = 0.0;
}
