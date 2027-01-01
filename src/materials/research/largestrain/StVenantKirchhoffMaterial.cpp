/** @file StVenantKirchhoffMaterial.cpp
 *  @brief Implementation of StVenantKirchhoffMaterial (linear elasticity
 *         for large strain models).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [30 December 2026] Created. (RB)
 */

#include <jem/base/Error.h>
#include <jem/util/Properties.h>

#include "materials/research/largestrain/StVenantKirchhoffMaterial.h"

using namespace jem;

//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------

StVenantKirchhoffMaterial::StVenantKirchhoffMaterial

  (const idx_t        rank,
   const Properties&  globdat)

    : HookeMaterial(rank, globdat, LARGE_STRAIN)
{
  JEM_PRECHECK(rank == 2 || rank == 3);
}


StVenantKirchhoffMaterial::~StVenantKirchhoffMaterial()
{}

//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

void StVenantKirchhoffMaterial::configure

  (const Properties&  props,
   const Properties&  globdat)
{
  HookeMaterial::configure(props, globdat);

  // The total Lagrangian model does not compute the thickness stretch,
  // which the Cauchy stress needs in plane stress.

  if (rank_ == 2 && state_ == PlaneStress)
  {
    props.propertyError(
      STATE_PROP,
      "StVenantKirchhoff supports PLANE_STRAIN and AXISYMMETRIC in 2D"
    );
  }
}

//-----------------------------------------------------------------------
//   clone
//-----------------------------------------------------------------------

Ref<Material> StVenantKirchhoffMaterial::clone() const
{
  return newInstance<StVenantKirchhoffMaterial>(*this);
}
