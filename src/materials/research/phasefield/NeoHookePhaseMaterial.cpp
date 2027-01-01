/** @file NeoHookePhaseMaterial.cpp
 *  @brief Compressible Neo-Hookean phase-field fracture material.
 *
 *  Isochoric-volumetric split:
 *
 *    Psi_dev = mu/2 ( J^(-2/3) I1 - 3 )
 *    Psi_vol = kappa/2 (ln J)^2
 *
 *  with C = I + 2E, I1 = tr(C), J = sqrt(det(C)). Second
 *  Piola-Kirchhoff stresses:
 *
 *    S_dev = mu J^(-2/3) [ I - (I1/3) C^(-1) ]
 *    S_vol = kappa ln(J) C^(-1)
 *
 *  For phase-field degradation S = g S_dev + S_vol and
 *  D = g D_dev + D_vol in volumetric compression. In volumetric
 *  tension (J > 1) the volumetric part is degraded as well, as in
 *  AmorPhaseMaterial.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [05 December 2026] Ported from falcon; see
 *       NeoHookePhaseMaterial.h. (RB)
 *     - [17 December 2026] volumetric part degraded for J > 1,
 *       as in AmorPhaseMaterial. (RB)
 */

#include <cmath>

#include <jem/base/Array.h>
#include <jem/base/ArithmeticException.h>
#include <jem/base/limits.h>
#include <jem/numeric/algebra/LUSolver.h>
#include <jem/util/Properties.h>

#include "materials/research/phasefield/NeoHookePhaseMaterial.h"
#include "util/Arrays.h"
#include "util/Constants.h"
#include "util/TensorUtils.h"

using namespace jem;
using jem::numeric::LUSolver;

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char* NeoHookePhaseMaterial::LAMBDA_PROP = "lambda";
const char* NeoHookePhaseMaterial::MU_PROP     = "mu";

//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------

NeoHookePhaseMaterial::NeoHookePhaseMaterial

  (const idx_t rank, const Properties& globdat)

    : PhaseFractureMaterial(rank, globdat, LARGE_STRAIN)

{
  JEM_PRECHECK(rank == 2 || rank == 3);

  lambda_ = 1.0;
  mu_     = 1.0;

  updateConfig();
}


NeoHookePhaseMaterial::~NeoHookePhaseMaterial()
{}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

void NeoHookePhaseMaterial::configure

  (const Properties& props, const Properties& globdat)

{
  using jem::maxOf;

  Material::configure(props, globdat);

  props.get(lambda_, LAMBDA_PROP, -maxOf(lambda_), maxOf(lambda_));
  props.get(mu_,     MU_PROP,     0.0,             maxOf(mu_));

  if (mu_ <= 0.0)
  {
    props.propertyError(MU_PROP, "mu must be positive");
  }

  if (lambda_ + TWO_THIRD * mu_ <= 0.0)
  {
    props.propertyError(
      LAMBDA_PROP,
      "bulk modulus kappa = lambda + 2/3 mu must be positive"
    );
  }

  rejectPlaneStress_(props, "NeoHookePhase");

  updateConfig();
}


//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------

void NeoHookePhaseMaterial::getConfig

  (const Properties& conf, const Properties& globdat) const

{
  Material::getConfig(conf, globdat);

  conf.set(LAMBDA_PROP, lambda_);
  conf.set(MU_PROP,     mu_);
}


//-----------------------------------------------------------------------
//   updateConfig
//-----------------------------------------------------------------------

void NeoHookePhaseMaterial::updateConfig()
{
  kappa_ = lambda_ + TWO_THIRD * mu_;
}


//-----------------------------------------------------------------------
//   getYoung
//-----------------------------------------------------------------------

double NeoHookePhaseMaterial::getYoung() const
{
  return mu_ * (3.0 * lambda_ + 2.0 * mu_) / (lambda_ + mu_);
}


//-----------------------------------------------------------------------
//   updateSplit
//-----------------------------------------------------------------------

double NeoHookePhaseMaterial::updateSplit

  (Vector&       stressP,
   Vector&       stressN,
   Matrix&       stiffP,
   Matrix&       stiffN,
   const Vector& strain,
   const idx_t   ipoint)

{
  const idx_t strCount = STRAIN_COUNTS[rank_];

  JEM_PRECHECK(strain.size() == strCount);

  // Right Cauchy-Green tensor C = I + 2E (full 3x3, also in 2D),
  // its inverse and determinant

  Matrix C(3, 3);
  Matrix Cinv(3, 3);
  double detC = 0.0;

  C = 2.0 * tensorUtils::voigt2tensorStrain(strain);

  for (idx_t i = 0; i < 3; ++i)
  {
    C(i, i) += 1.0;
  }

  Cinv = C;

  LUSolver::invert(Cinv, detC);

  // An exception, so that a stepper retries with a smaller step.
  // Also catches NaN.

  if (! (detC > 0.0))
  {
    throw ArithmeticException(
      JEM_FUNC,
      "Neo-Hookean phase material encountered det(C) <= 0"
    );
  }

  const double J    = std::sqrt(detC);
  const double lnJ  = std::log(J);
  const double I1   = tensorUtils::trace(C);
  const double I1d3 = ONE_THIRD * I1;
  const double muJ  = mu_ * std::pow(J, -TWO_THIRD);  // mu J^(-2/3)

  // Isochoric and volumetric 2nd Piola-Kirchhoff stresses

  Matrix Sdev(3, 3);
  Matrix Svol(3, 3);

  Sdev = (-muJ * I1d3) * Cinv;

  for (idx_t i = 0; i < 3; ++i)
  {
    Sdev(i, i) += muJ;
  }

  Svol = (kappa_ * lnJ) * Cinv;

  stressP = tensorUtils::tensor2voigtStress(Sdev, strCount);
  stressN = tensorUtils::tensor2voigtStress(Svol, strCount);

  // Consistent tangents dS/dE
  //
  //   Ddev_IJKL = mu J^(-2/3) [ (I1/3) ( Cinv_IK Cinv_JL + Cinv_IL Cinv_JK )
  //                           + (2 I1/9) Cinv_IJ Cinv_KL
  //                           - (2/3) ( delta_IJ Cinv_KL + Cinv_IJ delta_KL ) ]
  //
  //   Dvol_IJKL = kappa [ Cinv_IJ Cinv_KL
  //                     - ln(J) ( Cinv_IK Cinv_JL + Cinv_IL Cinv_JK ) ]

  Quadix Ddev(3, 3, 3, 3);
  Quadix Dvol(3, 3, 3, 3);

  for (idx_t i = 0; i < 3; ++i)
  {
    for (idx_t j = 0; j < 3; ++j)
    {
      const double dij = (i == j ? 1.0 : 0.0);

      for (idx_t k = 0; k < 3; ++k)
      {
        for (idx_t l = 0; l < 3; ++l)
        {
          const double dkl  = (k == l ? 1.0 : 0.0);
          const double sym  = Cinv(i, k) * Cinv(j, l)
                              + Cinv(i, l) * Cinv(j, k);
          const double dyad = Cinv(i, j) * Cinv(k, l);

          Ddev(i, j, k, l) =
            muJ * (I1d3 * sym
                   + TWO_THIRD * I1d3 * dyad
                   - TWO_THIRD * (dij * Cinv(k, l) + Cinv(i, j) * dkl));

          Dvol(i, j, k, l) = kappa_ * (dyad - lnJ * sym);
        }
      }
    }
  }

  stiffP = tensorUtils::tensor2voigt(Ddev, strCount);
  stiffN = tensorUtils::tensor2voigt(Dvol, strCount);

  // The isochoric energy always drives the phase field

  double psiP = 0.5 * mu_ * (std::pow(J, -TWO_THIRD) * I1 - 3.0);

  // Volumetric tension is degraded, and drives it too

  if (J > 1.0)
  {
    stressP += stressN;
    stiffP  += stiffN;

    stressN  = 0.0;
    stiffN   = 0.0;

    psiP    += 0.5 * kappa_ * lnJ * lnJ;
  }

  return psiP;
}


//-----------------------------------------------------------------------
//   clone
//-----------------------------------------------------------------------

Ref<Material> NeoHookePhaseMaterial::clone() const
{
  return newInstance<NeoHookePhaseMaterial>(*this);
}
