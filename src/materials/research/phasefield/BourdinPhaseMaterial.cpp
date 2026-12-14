/** @file BourdinPhaseMaterial.cpp
 *  @brief Phase-field fracture material without energy split.
 *
 *  This class implements a phase-field fracture material
 *  model without any split in the strain energy density
 *  (see DOI: 10.1016/S0022-5096(99)00028-9).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 05 August 2022
 *
 *  Updates (when, what and who)
 *     - [09 December 2022] Added Setters and a function updateConfig
 *       to update private members. (RB)
 *     - [05 December 2026] Ported from falcon to the eagle
 *       PhaseFractureMaterial interface. (RB)
 */

#include <jem/base/Array.h>
#include <jem/numeric/algebra/matmul.h>
#include <jem/numeric/utilities.h>
#include <jem/util/Properties.h>

#include "materials/research/phasefield/BourdinPhaseMaterial.h"
#include "util/Constants.h"

using namespace jem;
using jem::numeric::matmul;

//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------

BourdinPhaseMaterial::BourdinPhaseMaterial

  (const idx_t rank, const Properties& globdat)

    : PhaseFractureMaterial(rank, globdat, SMALL_STRAIN)

{
  JEM_PRECHECK(rank >= 1 && rank <= 3);

  elasticMat_ = newInstance<HookeMaterial>(rank, globdat);
  elasticMod_.ref(elasticMat_->getStiffMat());
}


BourdinPhaseMaterial::~BourdinPhaseMaterial()
{}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

void BourdinPhaseMaterial::configure

  (const Properties& props, const Properties& globdat)

{
  Material   ::configure(props, globdat);
  elasticMat_->configure(props, globdat);

  updateConfig();
}


//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------

void BourdinPhaseMaterial::getConfig

  (const Properties& conf, const Properties& globdat) const

{
  elasticMat_->getConfig(conf, globdat);
}


//-----------------------------------------------------------------------
//   updateConfig
//-----------------------------------------------------------------------

void BourdinPhaseMaterial::updateConfig()
{
  elasticMat_->updateConfig();

  elasticMod_.ref(elasticMat_->getStiffMat());
}


//-----------------------------------------------------------------------
//   updateSplit
//-----------------------------------------------------------------------

double BourdinPhaseMaterial::updateSplit

  (Vector&       stressP,
   Vector&       stressN,
   Matrix&       stiffP,
   Matrix&       stiffN,
   const Vector& strain,
   const idx_t   ipoint)

{
  matmul(stressP, elasticMod_, strain);

  stiffP  = elasticMod_;
  stressN = 0.0;
  stiffN  = 0.0;

  return 0.5 * dot(stressP, strain);
}


//-----------------------------------------------------------------------
//   getYoung
//-----------------------------------------------------------------------

double BourdinPhaseMaterial::getYoung() const
{
  return elasticMat_->getYoung();
}


//-----------------------------------------------------------------------
//   clone
//-----------------------------------------------------------------------

Ref<Material> BourdinPhaseMaterial::clone() const
{
  Ref<BourdinPhaseMaterial> mat = newInstance<BourdinPhaseMaterial>(*this);

  mat->elasticMat_ = staticCast<HookeMaterial>(elasticMat_->clone());
  mat->updateConfig();

  return mat;
}
