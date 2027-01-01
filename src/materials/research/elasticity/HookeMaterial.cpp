/*
 *  Copyright (C) 2007 TU Delft. All rights reserved.
 *
 *  This class implemens the isotropic elastic material
 *  This represents the material at a point in space.
 *  It is implemented in such a way that can be used for any
 *  discretisation methods, say finite elements, EFG and so on.
 *
 *  Author: V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *  Date: 30 November 2007
 *
 *  7 October 2014: make De 4x4 matrix for 2D problems (VPN).
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file HookeMaterial.cpp
 *  @brief Implementation of HookeMaterial (isotropic linear
 *         elasticity).
 *
 *  Authors: V.P. Nguyen, V.P.Nguyen@tudelft.nl (original author)
 *           R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */

#include <jem/base/Array.h>
#include <jem/base/Error.h>
#include <jem/base/System.h>
#include <jem/io/PrintWriter.h>
#include <jem/numeric/algebra/matmul.h>
#include <jem/numeric/algebra/utilities.h>
#include <jem/util/Properties.h>

#include "materials/research/elasticity/HookeMaterial.h"
#include "util/Constants.h"

#include <cstdlib>

using namespace jem;
using namespace jem::io;
using jem::numeric::matmul;

//=======================================================================
//   class HookeMaterial
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char* HookeMaterial::YOUNG_PROP   = "young";
const char* HookeMaterial::POISSON_PROP = "poisson";

const char* HookeMaterial::AREA_PROP    = "area";

//-----------------------------------------------------------------------
//   constructor and destructor
//-----------------------------------------------------------------------

HookeMaterial::HookeMaterial

  (idx_t rank, const Properties& globdat)
    : HookeMaterial(rank, globdat, SMALL_STRAIN)

{}

HookeMaterial::HookeMaterial

  (idx_t rank, const Properties& globdat, Kinematics kinematics)
    : Material(rank, globdat, kinematics)

{
  JEM_PRECHECK(rank >= 1 && rank <= 3);

  young_ = 1.0;
  poisson_ = 0.0;
  area_ = 1.0;

  // Make sure the stiffness matrix is valid even if configure()
  // is never called.

  computeStiffMat_();
}

HookeMaterial::~HookeMaterial() {}

//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

void HookeMaterial::configure

  (const Properties& props, const Properties& globdat)

{
  using jem::maxOf;

  Material::configure(props, globdat);

  // Elastic props. The upper bound of the Poisson ratio is kept
  // strictly below 0.5 (incompressible limit), since the stiffness
  // matrix divides by (1 - 2 nu).

  props.find(young_, YOUNG_PROP, 0.0, maxOf(young_));
  props.find(poisson_, POISSON_PROP, 0.0, 0.4999999);

  if (rank_ == 1)
  {
    props.find(area_, AREA_PROP, 0.0, maxOf(area_));
  }

  // Build the elastic stiffness matrix with the new parameters

  updateConfig();
}

//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------

void HookeMaterial::getConfig

  (const Properties& conf, const Properties& globdat) const
{
  Material::getConfig(conf, globdat);

  conf.set(YOUNG_PROP, young_);
  conf.set(POISSON_PROP, poisson_);

  if (rank_ == 1)
  {
    conf.set(AREA_PROP, area_);
  }
}

//-----------------------------------------------------------------------
//  updateConfig
//-----------------------------------------------------------------------

void HookeMaterial::updateConfig()

{
  computeStiffMat_();
}

//-----------------------------------------------------------------------
//  update
//-----------------------------------------------------------------------

void HookeMaterial::update

  (Vector& stress,        // Cauchy stress vector
   Matrix& stiff,         // material tangent stiffness
   const Vector& strain0, // prev. step strain
   const Vector& strain,  // current strain
   const double& time0,   // prev. step time
   const double& time,    // current time
   const double& temp0,   // prev. step temperature
   const double& temp,    // current temperature
   const idx_t ipoint     // material point
  )
{

  stiff = stiffMat_;
  matmul(stress, stiff, strain);
}

//-----------------------------------------------------------------------
//   getStiffMat
//-----------------------------------------------------------------------

Matrix HookeMaterial::getStiffMat() const
{
  return stiffMat_;
}

//-----------------------------------------------------------------------
//  clone
//-----------------------------------------------------------------------

Ref<Material> HookeMaterial::clone() const
{
  return newInstance<HookeMaterial>(*this);
}

//-----------------------------------------------------------------------
//  computeStiffMat_
//-----------------------------------------------------------------------

void HookeMaterial::computeStiffMat_()
{
  const int n = STRAIN_COUNTS[rank_];
  const double e = young_;
  const double nu = poisson_;

  stiffMat_.resize(n, n);
  stiffMat_ = 0.0;

  if (rank_ == 1)
  {
    stiffMat_(0, 0) = e * area_;
  }
  else if (rank_ == 3)
  {
    const double a = e / ((1.0 + nu) * (1.0 - 2.0 * nu));
    const double b = 0.5 * (1.0 - 2.0 * nu);
    const double c = 1.0 - nu;

    stiffMat_(0, 0) = a * c;
    stiffMat_(0, 1) = stiffMat_(0, 2) = a * nu;
    stiffMat_(1, 1) = stiffMat_(0, 0);
    stiffMat_(1, 2) = stiffMat_(0, 1);
    stiffMat_(2, 2) = stiffMat_(0, 0);
    stiffMat_(3, 3) = a * b;
    stiffMat_(4, 4) = stiffMat_(3, 3);
    stiffMat_(5, 5) = stiffMat_(3, 3);

    // Copy lower triangle of the stress-strain matrix.

    for (int i = 0; i < n; i++)
    {
      for (int j = 0; j < i; j++)
      {
        stiffMat_(i, j) = stiffMat_(j, i);
      }
    }
  }
  else if (state_ == PlaneStrain || state_ == AxiSymmetric)
  {
    // Full 3D stiffness restricted to {xx, yy, zz, xy}. In plane
    // strain eps_zz = 0; in axisymmetry zz is the hoop component.

    const double a = e / ((1.0 + nu) * (1.0 - 2.0 * nu));
    const double b = 0.5 * (1.0 - 2.0 * nu);
    const double c = 1.0 - nu;

    stiffMat_(0, 0) = a * c;
    stiffMat_(0, 1) = stiffMat_(1, 0) = a * nu;
    stiffMat_(0, 2) = a * nu;
    stiffMat_(1, 1) = a * c;
    stiffMat_(1, 2) = a * nu;
    stiffMat_(3, 3) = a * b;
    stiffMat_(2, 0) = a * nu;
    stiffMat_(2, 1) = a * nu;
    stiffMat_(2, 2) = a * c;
  }
  else if (state_ == PlaneStress)
  {
    const double a = e / (1.0 - nu * nu);

    stiffMat_(0, 0) = a;
    stiffMat_(0, 1) = stiffMat_(1, 0) = a * nu;
    stiffMat_(1, 1) = a;
    stiffMat_(3, 3) = a * 0.5 * (1.0 - nu);
  }
  else
  {
    throw Error(JEM_FUNC, "unsupported rank/state combination: rank "
                + String(rank_));
  }
}