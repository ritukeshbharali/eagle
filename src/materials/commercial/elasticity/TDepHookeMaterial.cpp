/** @file TDepHookeMaterial.cpp
 *  @brief Implementation of TDepHookeMaterial (temperature-dependent
 *         isotropic linear elasticity).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [08 December 2026] First version. (RB)
 */

#include <jem/base/Error.h>
#include <jem/base/limits.h>
#include <jem/numeric/algebra/matmul.h>
#include <jem/util/Properties.h>

#include "materials/commercial/elasticity/TDepHookeMaterial.h"
#include "util/Constants.h"

using namespace jem;
using jem::numeric::matmul;

//=======================================================================
//   class TDepHookeMaterial
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char* TDepHookeMaterial::YOUNG_PROP   = "young";
const char* TDepHookeMaterial::POISSON_PROP = "poisson";
const char* TDepHookeMaterial::AREA_PROP    = "area";

//-----------------------------------------------------------------------
//   constructors and destructor
//-----------------------------------------------------------------------

TDepHookeMaterial::TDepHookeMaterial

  (const idx_t rank, const Properties& globdat)

    : TDepMaterial(rank, globdat, SMALL_STRAIN),
      young_(1.0),
      poisson_(0.0),
      area_(1.0),
      stiffTemp_(0.0),
      stiffValid_(false)
{
  JEM_PRECHECK(rank >= 1 && rank <= 3);

  // Make sure the stiffness matrix is valid even if configure()
  // is never called.

  updateConfig();
}

TDepHookeMaterial::TDepHookeMaterial

  (const TDepHookeMaterial& rhs)

    : TDepMaterial(rhs),
      young_(rhs.young_),
      poisson_(rhs.poisson_),
      area_(rhs.area_),
      stiffMat_(rhs.stiffMat_.clone()),
      stiffTemp_(rhs.stiffTemp_),
      stiffValid_(rhs.stiffValid_)
{}

TDepHookeMaterial::~TDepHookeMaterial() {}

//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

void TDepHookeMaterial::configure

  (const Properties& props, const Properties& globdat)

{
  using jem::maxOf;

  TDepMaterial::configure(props, globdat);

  // Every table value is checked. The Poisson's ratio is kept strictly
  // inside (-1, 0.5), where D is positive definite; D divides by
  // (1 - 2 nu) and (1 + nu).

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

  updateConfig();
}

//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------

void TDepHookeMaterial::getConfig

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
//   updateConfig
//-----------------------------------------------------------------------

void TDepHookeMaterial::updateConfig()
{
  // Build D at the reference temperature. With constant tables this
  // is the only time D is built.

  stiffValid_ = false;

  setStiffTemp_(tref_);
}

//-----------------------------------------------------------------------
//   isTempDependent
//-----------------------------------------------------------------------

bool TDepHookeMaterial::isTempDependent() const
{
  return TDepMaterial::isTempDependent() ||
         ! young_.isConstant()           ||
         ! poisson_.isConstant();
}

//-----------------------------------------------------------------------
//   clone
//-----------------------------------------------------------------------

Ref<Material> TDepHookeMaterial::clone() const
{
  return newInstance<TDepHookeMaterial>(*this);
}

//-----------------------------------------------------------------------
//   getStiffMat
//-----------------------------------------------------------------------

Matrix TDepHookeMaterial::getStiffMat

  (const double T) const

{
  Matrix d;

  computeStiffMat_(d, young_.eval(T), poisson_.eval(T));

  return d;
}

//-----------------------------------------------------------------------
//   updateMech
//-----------------------------------------------------------------------

void TDepHookeMaterial::updateMech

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
  setStiffTemp_(temp);

  stiff = stiffMat_;
  matmul(stress, stiff, strain);
}

//-----------------------------------------------------------------------
//   setStiffTemp_
//-----------------------------------------------------------------------

void TDepHookeMaterial::setStiffTemp_

  (const double T)

{
  // Constant tables: D does not depend on T.

  const bool constant = young_.isConstant() && poisson_.isConstant();

  if (stiffValid_ && (constant || T == stiffTemp_))
  {
    return;
  }

  computeStiffMat_(stiffMat_, young_.eval(T), poisson_.eval(T));

  stiffTemp_  = T;
  stiffValid_ = true;
}

//-----------------------------------------------------------------------
//   computeStiffMat_
//-----------------------------------------------------------------------

void TDepHookeMaterial::computeStiffMat_

  (Matrix& d, const double e, const double nu) const

{
  const int n = STRAIN_COUNTS[rank_];

  d.resize(n, n);
  d = 0.0;

  if (rank_ == 1)
  {
    d(0, 0) = e * area_;
  }
  else if (rank_ == 3)
  {
    const double a = e / ((1.0 + nu) * (1.0 - 2.0 * nu));
    const double b = 0.5 * (1.0 - 2.0 * nu);
    const double c = 1.0 - nu;

    for (int i = 0; i < 3; i++)
    {
      for (int j = 0; j < 3; j++)
      {
        d(i, j) = a * nu;
      }

      d(i, i)         = a * c;
      d(i + 3, i + 3) = a * b;
    }
  }
  else if (state_ == PlaneStrain || state_ == AxiSymmetric)
  {
    // Full 3D stiffness restricted to {xx, yy, zz, xy}. In plane
    // strain eps_zz = 0; in axisymmetry zz is the hoop component.

    const double a = e / ((1.0 + nu) * (1.0 - 2.0 * nu));
    const double b = 0.5 * (1.0 - 2.0 * nu);
    const double c = 1.0 - nu;

    for (int i = 0; i < 3; i++)
    {
      for (int j = 0; j < 3; j++)
      {
        d(i, j) = a * nu;
      }

      d(i, i) = a * c;
    }

    d(3, 3) = a * b;
  }
  else if (state_ == PlaneStress)
  {
    const double a = e / (1.0 - nu * nu);

    d(0, 0) = a;
    d(0, 1) = d(1, 0) = a * nu;
    d(1, 1) = a;
    d(3, 3) = a * 0.5 * (1.0 - nu);
  }
  else
  {
    throw Error(JEM_FUNC, "unsupported rank/state combination: rank "
                + String(rank_));
  }
}
