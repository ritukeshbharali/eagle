/** @file TDepPlasticityMaterial.cpp
 *  @brief Implementation of TDepPlasticityMaterial.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [09 December 2026] First version. (RB)
 */

#include <cmath>

#include <jem/base/Error.h>
#include <jem/base/limits.h>
#include <jem/util/Properties.h>

#include "materials/commercial/plasticity/TDepPlasticityMaterial.h"
#include "util/Constants.h"

using namespace jem;

//=======================================================================
//   class TDepPlasticityMaterial
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char* TDepPlasticityMaterial::YOUNG_PROP   = "young";
const char* TDepPlasticityMaterial::POISSON_PROP = "poisson";
const char* TDepPlasticityMaterial::AREA_PROP    = "area";

//-----------------------------------------------------------------------
//   constructors and destructor
//-----------------------------------------------------------------------

TDepPlasticityMaterial::TDepPlasticityMaterial

  (const idx_t rank, const Properties& globdat)

    : TDepMaterial(rank, globdat, SMALL_STRAIN),
      young_(1.0),
      poisson_(0.0),
      area_(1.0),
      npoints_(0)
{
  JEM_PRECHECK(rank >= 1 && rank <= 3);
}

TDepPlasticityMaterial::TDepPlasticityMaterial

  (const TDepPlasticityMaterial& rhs)

    : TDepMaterial(rhs),
      young_(rhs.young_),
      poisson_(rhs.poisson_),
      area_(rhs.area_),
      npoints_(rhs.npoints_),
      hist0_(rhs.hist0_.clone()),
      hist_(rhs.hist_.clone()),
      loading0_(rhs.loading0_.clone()),
      loading_(rhs.loading_.clone())
{}

TDepPlasticityMaterial::~TDepPlasticityMaterial() {}

//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

void TDepPlasticityMaterial::configure

  (const Properties& props, const Properties& globdat)

{
  using jem::maxOf;

  TDepMaterial::configure(props, globdat);

  if (rank_ == 2 && state_ == PlaneStress)
  {
    props.propertyError(
      STATE_PROP,
      "PLANE_STRESS is not supported by the plasticity materials "
      "(use PLANE_STRAIN, AXISYMMETRIC, 1D or 3D)"
    );
  }

  readTable(young_,   props, YOUNG_PROP,   0.0, maxOf(0.0));
  readTable(poisson_, props, POISSON_PROP, -0.9999999, 0.4999999);

  if (young_.minValue() <= 0.0)
  {
    props.propertyError(YOUNG_PROP, "must be positive");
  }

  if (rank_ == 1)
  {
    props.find(area_, AREA_PROP, 0.0, maxOf(area_));
  }
}

//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------

void TDepPlasticityMaterial::getConfig

  (const Properties& conf, const Properties& globdat) const

{
  TDepMaterial::getConfig(conf, globdat);

  young_  .getConfig(conf, YOUNG_PROP);
  poisson_.getConfig(conf, POISSON_PROP);

  if (rank_ == 1)
  {
    conf.set(AREA_PROP, area_);
  }
}

//-----------------------------------------------------------------------
//   isTempDependent
//-----------------------------------------------------------------------

bool TDepPlasticityMaterial::isTempDependent() const
{
  return TDepMaterial::isTempDependent() ||
         ! young_.isConstant()           ||
         ! poisson_.isConstant();
}

//-----------------------------------------------------------------------
//   allocPoints, allocHistory_
//-----------------------------------------------------------------------

void TDepPlasticityMaterial::allocPoints

  (const idx_t npoints)

{
  npoints_ = npoints;

  allocHistory_();
}

void TDepPlasticityMaterial::allocHistory_()
{
  // The models allocate the points before they configure the material,
  // and the history size of some materials follows from their input.
  // So this is called again by updateConfig().

  const idx_t n = historySize_();

  hist0_   .resize(n, npoints_);
  hist_    .resize(n, npoints_);
  loading0_.resize(npoints_);
  loading_ .resize(npoints_);

  hist0_    = 0.0;
  hist_     = 0.0;
  loading0_ = false;
  loading_  = false;
}

//-----------------------------------------------------------------------
//   pointCount, commit, cancel, isLoading, wasLoading
//-----------------------------------------------------------------------

idx_t TDepPlasticityMaterial::pointCount() const
{
  return npoints_;
}

void TDepPlasticityMaterial::commit()
{
  hist0_    = hist_;
  loading0_ = loading_;
}

void TDepPlasticityMaterial::cancel()
{
  hist_    = hist0_;
  loading_ = loading0_;
}

bool TDepPlasticityMaterial::isLoading

  (const idx_t ipoint) const

{
  return loading_[ipoint];
}

bool TDepPlasticityMaterial::wasLoading

  (const idx_t ipoint) const

{
  return loading0_[ipoint];
}

//-----------------------------------------------------------------------
//   getHistory
//-----------------------------------------------------------------------

Vector TDepPlasticityMaterial::getHistory

  (const idx_t ipoint) const

{
  checkPoint_(ipoint);

  return Vector(hist_(ALL, ipoint).clone());
}

//-----------------------------------------------------------------------
//   checkPoint_
//-----------------------------------------------------------------------

void TDepPlasticityMaterial::checkPoint_

  (const idx_t ipoint) const

{
  if (ipoint < 0 || ipoint >= npoints_)
  {
    throw Error(
      JEM_FUNC,
      String::format("material point %d has no history (%d points "
                     "allocated; call allocPoints())", ipoint, npoints_)
    );
  }
}

//-----------------------------------------------------------------------
//   elastic_
//-----------------------------------------------------------------------

void TDepPlasticityMaterial::elastic_

  (double& k, double& g, double& e, const double T) const

{
  const double nu = poisson_.eval(T);

  e = young_.eval(T);
  g = e / (2.0 * (1.0 + nu));
  k = e / (3.0 * (1.0 - 2.0 * nu));
}

//-----------------------------------------------------------------------
//   toTensor_
//-----------------------------------------------------------------------

void TDepPlasticityMaterial::toTensor_

  (Vector& et, const Vector& strain) const

{
  et.resize(6);
  et = 0.0;

  if (rank_ == 3)
  {
    for (int i = 0; i < 3; i++)
    {
      et[i]     = strain[i];
      et[i + 3] = 0.5 * strain[i + 3];
    }
  }
  else
  {
    // {xx, yy, zz, xy}: zz is zero (plane strain) or the hoop strain

    et[0] = strain[0];
    et[1] = strain[1];
    et[2] = strain[2];
    et[3] = 0.5 * strain[3];
  }
}

//-----------------------------------------------------------------------
//   fromFull_
//-----------------------------------------------------------------------

void TDepPlasticityMaterial::fromFull_

  (Vector& stress, Matrix& stiff, const Vector& s6, const Matrix& d6) const

{
  const idx_t n = strainCount();

  for (idx_t i = 0; i < n; i++)
  {
    stress[i] = s6[i];

    for (idx_t j = 0; j < n; j++)
    {
      stiff(i, j) = d6(i, j);
    }
  }
}

//-----------------------------------------------------------------------
//   deviator_, norm_
//-----------------------------------------------------------------------

double TDepPlasticityMaterial::deviator_

  (Vector& dev, const Vector& t)

{
  const double tr = t[0] + t[1] + t[2];

  dev.resize(6);
  dev = t;

  for (int i = 0; i < 3; i++)
  {
    dev[i] -= tr / 3.0;
  }

  return tr;
}

double TDepPlasticityMaterial::norm_

  (const Vector& t)

{
  return std::sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2] +
                   2.0 * (t[3] * t[3] + t[4] * t[4] + t[5] * t[5]));
}

//-----------------------------------------------------------------------
//   addIdev_, addDyad_, addVol_
//-----------------------------------------------------------------------

// In the Voigt form (engineering shear strains) the deviatoric
// projector is: delta_ij - 1/3 on the normal block, 1/2 on the shear
// diagonal; n (x) n of a tensor vector n is simply n_i n_j.

void TDepPlasticityMaterial::addIdev_

  (Matrix& d6, const double c)

{
  for (int i = 0; i < 3; i++)
  {
    for (int j = 0; j < 3; j++)
    {
      d6(i, j) += c * ((i == j ? 1.0 : 0.0) - 1.0 / 3.0);
    }

    d6(i + 3, i + 3) += 0.5 * c;
  }
}

void TDepPlasticityMaterial::addDyad_

  (Matrix& d6, const Vector& n, const double c)

{
  for (int i = 0; i < 6; i++)
  {
    for (int j = 0; j < 6; j++)
    {
      d6(i, j) += c * n[i] * n[j];
    }
  }
}

void TDepPlasticityMaterial::addVol_

  (Matrix& d6, const double c)

{
  for (int i = 0; i < 3; i++)
  {
    for (int j = 0; j < 3; j++)
    {
      d6(i, j) += c;
    }
  }
}
