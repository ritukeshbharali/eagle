/** @file MooneyRivlinPhaseMaterial.cpp
 *  @brief Compressible Mooney-Rivlin phase-field fracture material.
 *
 *  Isochoric-volumetric strain energy:
 *
 *    Psi_dev = c1 (I1bar - 3) + c2 (I2bar - 3)
 *    Psi_vol = kappa/2 (ln J)^2
 *
 *  where C = I + 2E, I1 = tr(C), I2 = 1/2 [ I1^2 - tr(C^2) ],
 *  J = sqrt(det(C)), I1bar = J^(-2/3) I1, I2bar = J^(-4/3) I2.
 *
 *  The returned stress is the second Piola-Kirchhoff stress and the
 *  returned tangent is dS/dE. Phase-field degradation:
 *  S = g S_dev + S_vol, D = g D_dev + D_vol.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [05 December 2026] Ported from falcon; see
 *       MooneyRivlinPhaseMaterial.h. (RB)
 */

#include <cmath>

#include <jem/base/Array.h>
#include <jem/base/ArithmeticException.h>
#include <jem/base/limits.h>
#include <jem/numeric/algebra/LUSolver.h>
#include <jem/util/Properties.h>

#include "materials/research/phasefield/MooneyRivlinPhaseMaterial.h"
#include "util/Arrays.h"
#include "util/Constants.h"
#include "util/TensorUtils.h"

using namespace jem;
using jem::numeric::LUSolver;

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char* MooneyRivlinPhaseMaterial::C1_PROP    = "c1";
const char* MooneyRivlinPhaseMaterial::C2_PROP    = "c2";
const char* MooneyRivlinPhaseMaterial::KAPPA_PROP = "kappa";

//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------

MooneyRivlinPhaseMaterial::MooneyRivlinPhaseMaterial

  (const idx_t rank, const Properties& globdat)

    : PhaseFractureMaterial(rank, globdat, LARGE_STRAIN)

{
  JEM_PRECHECK(rank == 2 || rank == 3);

  c1_    = 0.5;
  c2_    = 0.0;
  kappa_ = 1.0;
}


MooneyRivlinPhaseMaterial::~MooneyRivlinPhaseMaterial()
{}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

void MooneyRivlinPhaseMaterial::configure

  (const Properties& props, const Properties& globdat)

{
  using jem::maxOf;

  Material::configure(props, globdat);

  props.get(c1_,    C1_PROP,    0.0, maxOf(c1_));
  props.get(c2_,    C2_PROP,    0.0, maxOf(c2_));
  props.get(kappa_, KAPPA_PROP, 0.0, maxOf(kappa_));

  if (c1_ + c2_ <= 0.0)
  {
    props.propertyError(C1_PROP, "Mooney-Rivlin requires c1 + c2 > 0");
  }

  if (kappa_ <= 0.0)
  {
    props.propertyError(KAPPA_PROP, "kappa must be positive");
  }

  rejectPlaneStress_(props, "MooneyRivlinPhase");
}


//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------

void MooneyRivlinPhaseMaterial::getConfig

  (const Properties& conf, const Properties& globdat) const

{
  Material::getConfig(conf, globdat);

  conf.set(C1_PROP,    c1_);
  conf.set(C2_PROP,    c2_);
  conf.set(KAPPA_PROP, kappa_);
}


//-----------------------------------------------------------------------
//   updateConfig
//-----------------------------------------------------------------------

void MooneyRivlinPhaseMaterial::updateConfig()
{
  // c1_, c2_ and kappa_ are primary parameters: nothing to update
}


//-----------------------------------------------------------------------
//   getYoung
//-----------------------------------------------------------------------

double MooneyRivlinPhaseMaterial::getYoung() const
{
  const double mu = 2.0 * (c1_ + c2_);

  return 9.0 * kappa_ * mu / (3.0 * kappa_ + mu);
}


//-----------------------------------------------------------------------
//   updateSplit
//-----------------------------------------------------------------------

double MooneyRivlinPhaseMaterial::updateSplit

  (Vector&       stressP,
   Vector&       stressN,
   Matrix&       stiffP,
   Matrix&       stiffN,
   const Vector& strain,
   const idx_t   ipoint)

{
  const idx_t strCount = STRAIN_COUNTS[rank_];

  JEM_PRECHECK(strain.size() == strCount);

  // Right Cauchy-Green tensor C = I + 2E, C^2, C^{-1} and det(C)

  Matrix C(3, 3);
  Matrix C2(3, 3);
  Matrix Cinv(3, 3);
  double detC = 0.0;

  C = 2.0 * tensorUtils::voigt2tensorStrain(strain);

  for (idx_t i = 0; i < 3; ++i)
  {
    C(i, i) += 1.0;
  }

  C2 = 0.0;

  for (idx_t i = 0; i < 3; ++i)
  {
    for (idx_t j = 0; j < 3; ++j)
    {
      for (idx_t k = 0; k < 3; ++k)
      {
        C2(i, j) += C(i, k) * C(k, j);
      }
    }
  }

  Cinv = C;

  LUSolver::invert(Cinv, detC);

  // An exception, so that a stepper retries with a smaller step.
  // Also catches NaN.

  if (! (detC > 0.0))
  {
    throw ArithmeticException(
      JEM_FUNC,
      "Mooney-Rivlin phase material encountered det(C) <= 0"
    );
  }

  const double J     = std::sqrt(detC);
  const double lnJ   = std::log(J);
  const double I1    = tensorUtils::trace(C);
  const double I2    = 0.5 * (I1 * I1 - tensorUtils::trace(C2));
  const double Jm23  = std::pow(J, -TWO_THIRD);
  const double Jm43  = Jm23 * Jm23;

  // Isochoric 2nd Piola-Kirchhoff stress S_dev = 2 dPsi_dev/dC with
  //
  //   d(I1bar)/dC = J^(-2/3) [ I - I1/3 C^{-1} ]
  //   d(I2bar)/dC = J^(-4/3) [ I1 I - C - 2 I2/3 C^{-1} ]
  //
  // and volumetric S_vol = kappa ln(J) C^{-1}

  Matrix Sdev(3, 3);
  Matrix Svol(3, 3);

  for (idx_t i = 0; i < 3; ++i)
  {
    for (idx_t j = 0; j < 3; ++j)
    {
      const double dij = (i == j ? 1.0 : 0.0);

      const double A1  = Jm23 * (dij - ONE_THIRD * I1 * Cinv(i, j));
      const double A2  = Jm43 * (I1 * dij - C(i, j)
                                 - TWO_THIRD * I2 * Cinv(i, j));

      Sdev(i, j) = 2.0 * (c1_ * A1 + c2_ * A2);
    }
  }

  Svol = (kappa_ * lnJ) * Cinv;

  stressP = tensorUtils::tensor2voigtStress(Sdev, strCount);
  stressN = tensorUtils::tensor2voigtStress(Svol, strCount);

  // Consistent tangents. Since S_dev = 2 dPsi_dev/dC and C = I + 2E,
  // D_dev = dS_dev/dE = 4 (c1 H1 + c2 H2), with H1 and H2 the
  // Hessians of I1bar and I2bar with respect to C.

  Quadix Ddev(3, 3, 3, 3);
  Quadix Dvol(3, 3, 3, 3);

  for (idx_t i = 0; i < 3; ++i)
  {
    for (idx_t j = 0; j < 3; ++j)
    {
      const double dij = (i == j ? 1.0 : 0.0);

      // Q_ij = I1 delta_ij - C_ij - 2/3 I2 Cinv_ij

      const double Qij = I1 * dij - C(i, j) - TWO_THIRD * I2 * Cinv(i, j);

      for (idx_t k = 0; k < 3; ++k)
      {
        for (idx_t l = 0; l < 3; ++l)
        {
          const double dkl     = (k == l ? 1.0 : 0.0);

          const double I4sym   =
            0.5 * ((i == k && j == l ? 1.0 : 0.0) +
                   (i == l && j == k ? 1.0 : 0.0));

          const double CinvSym = Cinv(i, k) * Cinv(j, l)
                                 + Cinv(i, l) * Cinv(j, k);

          // Hessian of I1bar

          const double H1 =
            Jm23 * (- ONE_THIRD * (Cinv(k, l) * dij + dkl * Cinv(i, j))
                    + (I1 / 9.0) * Cinv(i, j) * Cinv(k, l)
                    + (I1 / 6.0) * CinvSym);

          // dQ_ij / dC_kl

          const double dQ =
            dij * dkl
            - I4sym
            - TWO_THIRD * (I1 * dkl - C(k, l)) * Cinv(i, j)
            + ONE_THIRD * I2 * CinvSym;

          // Hessian of I2bar

          const double H2 =
            Jm43 * (- TWO_THIRD * Cinv(k, l) * Qij + dQ);

          Ddev(i, j, k, l) = 4.0 * (c1_ * H1 + c2_ * H2);

          Dvol(i, j, k, l) =
            kappa_ * (Cinv(i, j) * Cinv(k, l) - lnJ * CinvSym);
        }
      }
    }
  }

  stiffP = tensorUtils::tensor2voigt(Ddev, strCount);
  stiffN = tensorUtils::tensor2voigt(Dvol, strCount);

  // Only the isochoric energy drives the phase field

  return c1_ * (Jm23 * I1 - 3.0) + c2_ * (Jm43 * I2 - 3.0);
}


//-----------------------------------------------------------------------
//   clone
//-----------------------------------------------------------------------

Ref<Material> MooneyRivlinPhaseMaterial::clone() const
{
  return newInstance<MooneyRivlinPhaseMaterial>(*this);
}
