/** @file KinHardeningMaterial.cpp
 *  @brief Implementation of KinHardeningMaterial (Besseling sublayer
 *         model).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [09 December 2026] First version. (RB)
 */

#include <cmath>

#include <jem/base/Error.h>
#include <jem/base/array/operators.h>
#include <jem/util/Properties.h>

#include "materials/commercial/plasticity/KinHardeningMaterial.h"

using namespace jem;

//=======================================================================
//   class KinHardeningMaterial
//=======================================================================

//-----------------------------------------------------------------------
//   constructors and destructor
//-----------------------------------------------------------------------

KinHardeningMaterial::KinHardeningMaterial

  (const idx_t rank, const Properties& globdat)

    : TDepPlasticityMaterial(rank, globdat),
      cacheValid_(false),
      cacheTemp_(0.0),
      wElastic_(0.0)
{}

KinHardeningMaterial::KinHardeningMaterial

  (const KinHardeningMaterial& rhs)

    : TDepPlasticityMaterial(rhs),
      cacheValid_(false),
      cacheTemp_(0.0),
      wElastic_(0.0)
{}

KinHardeningMaterial::~KinHardeningMaterial() {}

//-----------------------------------------------------------------------
//   historySize_
//-----------------------------------------------------------------------

idx_t KinHardeningMaterial::historySize_() const
{
  return (rank_ == 1 ? 1 : 6) * layerCount();
}

//-----------------------------------------------------------------------
//   getLayers
//-----------------------------------------------------------------------

void KinHardeningMaterial::getLayers

  (Vector& w, Vector& sy, double& wElastic, const double T) const

{
  double k, g, e;

  elastic_(k, g, e, T);

  const double nu = poisson_.eval(T);

  Vector eps, sig;
  double finalSlope;

  getCurve(eps, sig, finalSlope, T);

  const idx_t n = eps.size();

  w .resize(n);
  sy.resize(n);

  double wPrev = 0.0;

  for (idx_t i = 0; i < n; i++)
  {
    // slope after point i

    const double et = (i < n - 1) ?
                      (sig[i + 1] - sig[i]) / (eps[i + 1] - eps[i]) : finalSlope;

    const double wCum = (rank_ == 1) ? (e - et) / e :
                        (e - et) / (e - (1.0 - 2.0 * nu) * et / 3.0);

    w[i]  = wCum - wPrev;
    wPrev = wCum;

    sy[i] = (rank_ == 1) ? e * eps[i] :
            (3.0 * e * eps[i] - (1.0 - 2.0 * nu) * sig[i]) / (2.0 * (1.0 + nu));
  }

  wElastic = 1.0 - wPrev;
}

//-----------------------------------------------------------------------
//   checkLayers_
//-----------------------------------------------------------------------

void KinHardeningMaterial::checkLayers_

  (const Properties& props, const char* name, const double T) const

{
  Vector w, sy;
  double wElastic;

  getLayers(w, sy, wElastic, T);

  for (idx_t i = 0; i < w.size(); i++)
  {
    if (w[i] < -1.0e-12)
    {
      props.propertyError(
        name,
        String::format("at T = %g the slope of the curve increases "
                       "after point %d; kinematic hardening needs a "
                       "curve whose slope does not increase", T, i)
      );
    }

    if (! (sy[i] > 0.0))
    {
      props.propertyError(
        name,
        String::format("at T = %g sublayer %d has no positive yield "
                       "stress", T, i)
      );
    }
  }

  if (wElastic < -1.0e-12)
  {
    props.propertyError(name,
                        String::format("negative elastic weight at "
                                       "T = %g", T));
  }
}

//-----------------------------------------------------------------------
//   setLayerTemp_
//-----------------------------------------------------------------------

void KinHardeningMaterial::setLayerTemp_

  (const double T)

{
  if (cacheValid_ && T == cacheTemp_)
  {
    return;
  }

  getLayers(w_, sy_, wElastic_, T);

  for (idx_t i = 0; i < w_.size(); i++)
  {
    if (w_[i] < -1.0e-12)
    {
      throw Error(
        JEM_FUNC,
        String::format("negative sublayer weight at T = %g: the "
                       "interpolated curve has an increasing slope", T)
      );
    }
  }

  cacheTemp_  = T;
  cacheValid_ = true;
}

//-----------------------------------------------------------------------
//   updateMech
//-----------------------------------------------------------------------

void KinHardeningMaterial::updateMech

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
  setLayerTemp_(temp);

  double k, g, e;

  elastic_(k, g, e, temp);

  const idx_t nl = layerCount();

  hist_(ALL, ipoint) = hist0_(ALL, ipoint);
  loading_[ipoint]   = false;

  // -------------------------------------------------------------------
  //  1D: uniaxial stress
  // -------------------------------------------------------------------

  if (rank_ == 1)
  {
    const double eps = strain[0];

    double sig = wElastic_ * e * eps;
    double tan = wElastic_ * e;

    for (idx_t l = 0; l < nl; l++)
    {
      const double sl = e * (eps - hist0_(l, ipoint));

      if (std::abs(sl) > sy_[l])
      {
        const double sign = sl > 0.0 ? 1.0 : -1.0;

        hist_(l, ipoint) += sign * (std::abs(sl) - sy_[l]) / e;
        loading_[ipoint]  = true;

        sig += w_[l] * sign * sy_[l];
      }
      else
      {
        sig += w_[l] * sl;
        tan += w_[l] * e;
      }
    }

    stress[0]   = area_ * sig;
    stiff(0, 0) = area_ * tan;

    return;
  }

  // -------------------------------------------------------------------
  //  2D (plane strain, axisymmetric) and 3D
  // -------------------------------------------------------------------

  toTensor_(et_, strain);

  const double tr = deviator_(dev_, et_);

  str_.resize(6);
  s6_ .resize(6);
  d6_ .resize(6, 6);

  s6_ = 0.0;
  d6_ = 0.0;

  addVol_(d6_, k);

  // Elastic sublayer

  if (wElastic_ > 0.0)
  {
    s6_ += wElastic_ * 2.0 * g * dev_;
    addIdev_(d6_, wElastic_ * 2.0 * g);
  }

  // Yielding sublayers: radial return, perfectly plastic (H = 0)

  const double g2 = 6.0 * g * g;

  for (idx_t l = 0; l < nl; l++)
  {
    const idx_t j0 = 6 * l;

    for (int i = 0; i < 6; i++)
    {
      str_[i] = 2.0 * g * (dev_[i] - hist0_(j0 + i, ipoint));
    }

    const double snorm = norm_(str_);
    const double q     = std::sqrt(1.5) * snorm;
    const double wl    = w_[l];

    addIdev_(d6_, wl * 2.0 * g);

    if (q > sy_[l])
    {
      const double dgam = (q - sy_[l]) / (3.0 * g);
      const double fac  = std::sqrt(1.5) * dgam / snorm;

      for (int i = 0; i < 6; i++)
      {
        hist_(j0 + i, ipoint) = hist0_(j0 + i, ipoint) + fac * str_[i];
      }

      loading_[ipoint] = true;

      addIdev_(d6_, -wl * g2 * dgam / q);

      Vector n(str_ / snorm);

      addDyad_(d6_, n, wl * g2 * (dgam / q - 1.0 / (3.0 * g)));

      str_ *= sy_[l] / q;
    }

    s6_ += wl * str_;
  }

  for (int i = 0; i < 3; i++)
  {
    s6_[i] += k * tr;
  }

  fromFull_(stress, stiff, s6_, d6_);
}
