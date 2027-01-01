/** @file NeoHookeMaterial.cpp
 *  @brief Compressible Neo-Hookean hyperelastic material (large strain).
 *
 *  Isochoric-volumetric split:
 *
 *    Psi_dev = mu/2 ( J^(-2/3) I1 - 3 )
 *    Psi_vol = kappa/2 (ln J)^2
 *
 *    kappa = lambda + 2 mu / 3
 *
 *  with
 *
 *    C  = I + 2 E
 *    I1 = tr(C)
 *    J  = sqrt(det(C))
 *
 *  Second Piola-Kirchhoff stresses:
 *
 *    S_dev = mu J^(-2/3) [ I - (I1/3) C^(-1) ]
 *    S_vol = kappa ln(J) C^(-1)
 *
 *  For small strains the response reduces to isotropic linear
 *  elasticity with Lame parameters lambda and mu.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [03 December 2026] Ported to the eagle Material interface; see
 *       NeoHookeMaterial.h. (RB)
 */

#include <cmath>

#include <jem/base/ArithmeticException.h>
#include <jem/base/limits.h>
#include <jem/util/Properties.h>
#include <jem/numeric/algebra/LUSolver.h>

#include "util/Constants.h"
#include "util/TensorUtils.h"
#include "materials/research/largestrain/NeoHookeMaterial.h"

using namespace jem;
using jem::numeric::LUSolver;

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char* NeoHookeMaterial::LAMBDA_PROP = "lambda";
const char* NeoHookeMaterial::MU_PROP     = "mu";

//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------

NeoHookeMaterial::NeoHookeMaterial

  (const idx_t        rank,
   const Properties&  globdat)

    : Material(rank, globdat, LARGE_STRAIN)
{
  JEM_PRECHECK(rank == 2 || rank == 3);

  lambda_ = 1.0;
  mu_     = 1.0;
  kappa_  = lambda_ + TWO_THIRD * mu_;
}


NeoHookeMaterial::~NeoHookeMaterial()
{}

//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

void NeoHookeMaterial::configure

  (const Properties&  props,
   const Properties&  globdat)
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

  // The 2D update uses the full 3x3 tensors with E_zz from the strain
  // vector: zero in plane strain, the hoop strain in axisymmetry.

  if (rank_ == 2 && state_ == PlaneStress)
  {
    props.propertyError(
      STATE_PROP,
      "NeoHooke supports PLANE_STRAIN and AXISYMMETRIC in 2D"
    );
  }

  updateConfig();
}

//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------

void NeoHookeMaterial::getConfig

  (const Properties&  conf,
   const Properties&  globdat) const
{
  Material::getConfig(conf, globdat);

  conf.set(LAMBDA_PROP, lambda_);
  conf.set(MU_PROP,     mu_);
}

//-----------------------------------------------------------------------
//   updateConfig
//-----------------------------------------------------------------------

void NeoHookeMaterial::updateConfig()
{
  kappa_ = lambda_ + TWO_THIRD * mu_;
}

//-----------------------------------------------------------------------
//   update
//-----------------------------------------------------------------------

void NeoHookeMaterial::update

  (Vector&        stress,
   Matrix&        stiff,
   const Vector&  strain0,
   const Vector&  strain,
   const double&  time0,
   const double&  time,
   const double&  temp0,
   const double&  temp,
   const idx_t    ipoint)
{
  const idx_t strCount = STRAIN_COUNTS[rank_];

  JEM_PRECHECK(strain.size() == strCount);

  // Green-Lagrange strain tensor (full 3x3, also in 2D; in plane
  // strain the zz component of the vector is zero).
  //
  // 2D vector convention: { Exx, Eyy, Ezz, 2Exy }
  // 3D vector convention: { Exx, Eyy, Ezz, 2Exy, 2Eyz, 2Ezx }

  Matrix E = tensorUtils::voigt2tensorStrain(strain);

  // Right Cauchy-Green tensor C = I + 2E, its inverse and det(C)

  Matrix C(3, 3);
  Matrix Cinv(3, 3);
  double detC = 0.0;

  C = 2.0 * E;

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
      "Neo-Hookean material encountered det(C) <= 0"
    );
  }

  const double J     = std::sqrt(detC);
  const double lnJ   = std::log(J);
  const double I1d3  = ONE_THIRD * tensorUtils::trace(C);
  const double muJ   = mu_ * std::pow(J, -TWO_THIRD);  // mu J^(-2/3)

  // 2nd Piola-Kirchhoff stress
  //
  //   S = mu J^(-2/3) [ I - I1/3 C^{-1} ] + kappa ln(J) C^{-1}

  Matrix S(3, 3);

  S = (kappa_ * lnJ - muJ * I1d3) * Cinv;

  for (idx_t i = 0; i < 3; ++i)
  {
    S(i, i) += muJ;
  }

  // Consistent material tangent dS/dE
  //
  //   D_IJKL = mu J^(-2/3) [ (I1/3) ( Cinv_IK Cinv_JL + Cinv_IL Cinv_JK )
  //                        + (2 I1/9) Cinv_IJ Cinv_KL
  //                        - (2/3) ( delta_IJ Cinv_KL + Cinv_IJ delta_KL ) ]
  //          + kappa [ Cinv_IJ Cinv_KL
  //                  - ln(J) ( Cinv_IK Cinv_JL + Cinv_IL Cinv_JK ) ]

  Quadix D(3, 3, 3, 3);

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

          D(i, j, k, l) =
            muJ * (I1d3 * sym
                   + TWO_THIRD * I1d3 * dyad
                   - TWO_THIRD * (dij * Cinv(k, l) + Cinv(i, j) * dkl))
            + kappa_ * (dyad - lnJ * sym);
        }
      }
    }
  }

  stress = tensorUtils::tensor2voigtStress(S, strCount);
  stiff  = tensorUtils::tensor2voigt(D, strCount);
}

//-----------------------------------------------------------------------
//   clone
//-----------------------------------------------------------------------

Ref<Material> NeoHookeMaterial::clone() const
{
  return newInstance<NeoHookeMaterial>(*this);
}
