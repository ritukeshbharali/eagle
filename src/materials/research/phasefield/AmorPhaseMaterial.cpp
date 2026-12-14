/** @file AmorPhaseMaterial.cpp
 *  @brief Phase-field fracture material with the Amor split.
 *
 *  This class implements a phase-field fracture material
 *  model. Vol-dev decomposition of the strain energy
 *  density is carried out based on Amor et. al. (2009).
 *  (see DOI: 10.1016/j.jmps.2009.04.011).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 05 August 2022
 *
 *  Updates (when, what and who)
 *     - [09 December 2022] Added Setters and a function updateConfig
 *       to update private members. (RB)
 *     - [05 December 2026] Ported from falcon; see
 *       AmorPhaseMaterial.h. (RB)
 */

#include <jem/base/Array.h>
#include <jem/base/limits.h>
#include <jem/numeric/algebra/matmul.h>
#include <jem/numeric/utilities.h>
#include <jem/util/Properties.h>

#include "materials/research/phasefield/AmorPhaseMaterial.h"
#include "util/Constants.h"

using namespace jem;
using jem::numeric::matmul;

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char* AmorPhaseMaterial::YOUNG_PROP   = "young";
const char* AmorPhaseMaterial::POISSON_PROP = "poisson";

//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------

AmorPhaseMaterial::AmorPhaseMaterial

  (const idx_t rank, const Properties& globdat)

    : PhaseFractureMaterial(rank, globdat, SMALL_STRAIN)

{
  JEM_PRECHECK(rank == 2 || rank == 3);

  young_   = 1.0;
  poisson_ = 0.0;

  // Volumetric and deviatoric projections in Voigt form. Normal
  // components: PVol = 1 1^T, PDev = I - 1/3 1 1^T. Shear (engineering
  // strain): PDev = 1/2, so that 2G PDev eps gives the shear stress.

  const idx_t n = STRAIN_COUNTS[rank_];

  PVol_.resize(n, n);
  PDev_.resize(n, n);

  PVol_ = 0.0;
  PDev_ = 0.0;

  for (idx_t i = 0; i < 3; i++)
  {
    for (idx_t j = 0; j < 3; j++)
    {
      PVol_(i, j) = 1.0;
      PDev_(i, j) = (i == j) ? TWO_THIRD : -ONE_THIRD;
    }
  }

  for (idx_t i = 3; i < n; i++)
  {
    PDev_(i, i) = 0.5;
  }

  updateConfig();
}


AmorPhaseMaterial::~AmorPhaseMaterial()
{}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

void AmorPhaseMaterial::configure

  (const Properties& props, const Properties& globdat)

{
  using jem::maxOf;

  Material::configure(props, globdat);

  props.get(young_,   YOUNG_PROP,   0.0, maxOf(young_));
  props.get(poisson_, POISSON_PROP, -0.9999999, 0.4999999);

  rejectPlaneStress_(props, "AmorPhase");

  updateConfig();
}


//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------

void AmorPhaseMaterial::getConfig

  (const Properties& conf, const Properties& globdat) const

{
  Material::getConfig(conf, globdat);

  conf.set(YOUNG_PROP,   young_);
  conf.set(POISSON_PROP, poisson_);
}


//-----------------------------------------------------------------------
//   updateConfig
//-----------------------------------------------------------------------

void AmorPhaseMaterial::updateConfig()
{
  K_ = young_ / (3.0 * (1.0 - 2.0 * poisson_));
  G_ = young_ / (2.0 * (1.0 + poisson_));
}


//-----------------------------------------------------------------------
//   updateSplit
//-----------------------------------------------------------------------

double AmorPhaseMaterial::updateSplit

  (Vector&       stressP,
   Vector&       stressN,
   Matrix&       stiffP,
   Matrix&       stiffN,
   const Vector& strain,
   const idx_t   ipoint)

{
  const double trace = strain[0] + strain[1] + strain[2];

  stiffP = (2.0 * G_) * PDev_;

  if (trace > 0.0)
  {
    stiffP += K_ * PVol_;
    stiffN  = 0.0;
  }
  else
  {
    stiffN  = K_ * PVol_;
  }

  matmul(stressP, stiffP, strain);
  matmul(stressN, stiffN, strain);

  // Psi+ is quadratic in eps, so Psi+ = 1/2 sigma+ . eps

  return 0.5 * dot(stressP, strain);
}


//-----------------------------------------------------------------------
//   clone
//-----------------------------------------------------------------------

Ref<Material> AmorPhaseMaterial::clone() const
{
  return newInstance<AmorPhaseMaterial>(*this);
}
