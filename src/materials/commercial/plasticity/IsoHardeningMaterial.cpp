/** @file IsoHardeningMaterial.cpp
 *  @brief Implementation of IsoHardeningMaterial (radial return with
 *         isotropic hardening).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [09 December 2026] First version. (RB)
 */

#include <cmath>

#include <jem/base/ArithmeticException.h>
#include <jem/base/array/operators.h>

#include "materials/commercial/plasticity/IsoHardeningMaterial.h"

using namespace jem;

//=======================================================================
//   class IsoHardeningMaterial
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const idx_t IsoHardeningMaterial::EPSP_EQ = 6;

//-----------------------------------------------------------------------
//   constructor and destructor
//-----------------------------------------------------------------------

IsoHardeningMaterial::IsoHardeningMaterial

  (const idx_t rank, const Properties& globdat)

    : TDepPlasticityMaterial(rank, globdat)
{}

IsoHardeningMaterial::~IsoHardeningMaterial() {}

//-----------------------------------------------------------------------
//   historySize_
//-----------------------------------------------------------------------

idx_t IsoHardeningMaterial::historySize_() const
{
  return 7;
}

//-----------------------------------------------------------------------
//   getEqPlasticStrain
//-----------------------------------------------------------------------

double IsoHardeningMaterial::getEqPlasticStrain

  (const idx_t ipoint) const

{
  checkPoint_(ipoint);

  return hist_(EPSP_EQ, ipoint);
}

//-----------------------------------------------------------------------
//   updateMech
//-----------------------------------------------------------------------

void IsoHardeningMaterial::updateMech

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
  checkPoint_(ipoint);

  double k, g, e;

  elastic_(k, g, e, temp);

  const double p0 = hist0_(EPSP_EQ, ipoint);

  double slope, pNext;

  const double sy = yieldStress(p0, temp, slope, pNext);

  // Start from the last converged step

  hist_(ALL, ipoint) = hist0_(ALL, ipoint);
  loading_[ipoint]   = false;

  // -------------------------------------------------------------------
  //  1D: uniaxial stress
  // -------------------------------------------------------------------

  if (rank_ == 1)
  {
    const double sTr = e * (strain[0] - hist0_(0, ipoint));
    const double q   = std::abs(sTr);

    if (q <= sy)
    {
      stress[0]   = area_ * sTr;
      stiff(0, 0) = area_ * e;
      return;
    }

    const double dgam = returnMap_(q, e, p0, temp, slope);
    const double sign = sTr > 0.0 ? 1.0 : -1.0;

    hist_(0,       ipoint) += sign * dgam;
    hist_(EPSP_EQ, ipoint)  = p0 + dgam;
    loading_[ipoint]        = true;

    stress[0]   = area_ * (sTr - sign * e * dgam);
    stiff(0, 0) = area_ * e * slope / (e + slope);

    return;
  }

  // -------------------------------------------------------------------
  //  2D (plane strain, axisymmetric) and 3D
  // -------------------------------------------------------------------

  toTensor_(et_, strain);

  const double tr = deviator_(dev_, et_);

  str_.resize(6);

  for (int i = 0; i < 6; i++)
  {
    str_[i] = 2.0 * g * (dev_[i] - hist0_(i, ipoint));
  }

  const double snorm = norm_(str_);
  const double q     = std::sqrt(1.5) * snorm;

  s6_.resize(6);
  d6_.resize(6, 6);
  d6_ = 0.0;

  addVol_ (d6_, k);
  addIdev_(d6_, 2.0 * g);

  if (q > sy)
  {
    const double dgam = returnMap_(q, 3.0 * g, p0, temp, slope);
    const double fac  = std::sqrt(1.5) * dgam / snorm;

    // N = s_tr / |s_tr|; d epsp = sqrt(3/2) dgam N

    for (int i = 0; i < 6; i++)
    {
      hist_(i, ipoint) = hist0_(i, ipoint) + fac * str_[i];
    }

    hist_(EPSP_EQ, ipoint) = p0 + dgam;
    loading_[ipoint]       = true;

    // Consistent tangent

    const double g2 = 6.0 * g * g;

    addIdev_(d6_, -g2 * dgam / q);

    Vector n(str_ / snorm);

    addDyad_(d6_, n, g2 * (dgam / q - 1.0 / (3.0 * g + slope)));

    str_ *= 1.0 - 3.0 * g * dgam / q;
  }

  for (int i = 0; i < 6; i++)
  {
    s6_[i] = str_[i];
  }

  for (int i = 0; i < 3; i++)
  {
    s6_[i] += k * tr;
  }

  fromFull_(stress, stiff, s6_, d6_);
}

//-----------------------------------------------------------------------
//   returnMap_
//-----------------------------------------------------------------------

double IsoHardeningMaterial::returnMap_

  (const double q,
   const double c,
   const double p0,
   const double T,
   double&      slope) const

{
  // r(p) = q - c (p - p0) - sigma_y(p) decreases along every segment
  // with rate c + H. Walk to the segment where it changes sign.

  double p = p0;
  double pNext;

  for (int iter = 0; iter < 100000; iter++)
  {
    const double sy = yieldStress(p, T, slope, pNext);
    const double r  = q - c * (p - p0) - sy;
    const double dp = r / (c + slope);

    if (p + dp <= pNext)
    {
      return p + dp - p0;
    }

    p = pNext;
  }

  // An exception, so that a stepper retries with a smaller step

  throw ArithmeticException(JEM_FUNC, "return mapping did not converge");
}
