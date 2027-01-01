/** @file Material.cpp
 *  @brief Base class for small strain and large strain materials.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [03 December 2026] Replaces SmallStrainMaterial. (RB)
 */

#include <jem/base/Error.h>
#include <jem/base/limits.h>
#include <jem/util/Properties.h>

#include "materials/research/phasefield/AmorPhaseMaterial.h"
#include "materials/research/phasefield/BourdinPhaseMaterial.h"
#include "materials/research/damage/DamageMaterial.h"
#include "materials/research/elasticity/HookeMaterial.h"
#include "materials/research/Material.h"
#include "materials/research/phasefield/MiehePhaseMaterial.h"
#include "materials/research/phasefield/MooneyRivlinPhaseMaterial.h"
#include "materials/research/largestrain/NeoHookeMaterial.h"
#include "materials/research/largestrain/StVenantKirchhoffMaterial.h"
#include "materials/research/phasefield/NeoHookePhaseMaterial.h"
#include "materials/commercial/elasticity/TDepHookeMaterial.h"
#include "materials/commercial/plasticity/BisoMaterial.h"
#include "materials/commercial/plasticity/BkinMaterial.h"
#include "materials/commercial/plasticity/MisoMaterial.h"
#include "materials/commercial/plasticity/MkinMaterial.h"
#include "util/Constants.h"

using namespace jem;

//=======================================================================
//   class Material
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char* Material::STATE_PROP = "state";
const char* Material::RHO_PROP   = "rho";

//-----------------------------------------------------------------------
//   constructors and destructor
//-----------------------------------------------------------------------

Material::Material

  (const idx_t       rank,
   const Properties& globdat,
   const Kinematics  kinematics)

    : rank_(rank), state_(PlaneStrain), rho_(0.0), kinematics_(kinematics)
{}

Material::~Material() {}

//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

void Material::configure

  (const Properties& props, const Properties& globdat)

{
  using jem::maxOf;

  props.find(rho_, RHO_PROP, 0.0, maxOf(rho_));

  String state;

  if (props.find(state, STATE_PROP))
  {
    if (state == "PLANE_STRAIN")
    {
      state_ = PlaneStrain;
    }
    else if (state == "PLANE_STRESS")
    {
      state_ = PlaneStress;
    }
    else if (state == "AXISYMMETRIC")
    {
      state_ = AxiSymmetric;
    }
    else
    {
      props.propertyError(
        STATE_PROP,
        "invalid state: " + state +
        " (should be PLANE_STRAIN, PLANE_STRESS or AXISYMMETRIC)"
      );
    }
  }
}

//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------

void Material::getConfig(const Properties& conf,
                         const Properties& globdat) const
{
  conf.set(RHO_PROP, rho_);

  if (rank_ == 2)
  {
    conf.set(STATE_PROP, stateName_(state_));
  }
}

//-----------------------------------------------------------------------
//   allocPoints
//-----------------------------------------------------------------------

void Material::allocPoints

  (const idx_t npoints)

{
  // Base class has no points to allocate currently
}

//-----------------------------------------------------------------------
//   deallocPoints
//-----------------------------------------------------------------------

void Material::deallocPoints

  (const idx_t npoints)

{
  // Base class has no points to deallocate currently
}

//-----------------------------------------------------------------------
//   pointCount
//-----------------------------------------------------------------------

idx_t Material::pointCount() const

{
  return -1;
}

//-----------------------------------------------------------------------
//   commit
//-----------------------------------------------------------------------

void Material::commit() {}

//-----------------------------------------------------------------------
//   checkCommit
//-----------------------------------------------------------------------

void Material::checkCommit

  (const Properties& params)

{}

//-----------------------------------------------------------------------
//   cancel
//-----------------------------------------------------------------------

void Material::cancel() {}

//-----------------------------------------------------------------------
//   isLoading
//-----------------------------------------------------------------------

bool Material::isLoading

  (idx_t ipoint) const

{
  return false;
}

//-----------------------------------------------------------------------
//   wasLoading
//-----------------------------------------------------------------------

bool Material::wasLoading

  (idx_t ipoint) const

{
  return false;
}

//-----------------------------------------------------------------------
//   strainCount
//-----------------------------------------------------------------------

idx_t Material::strainCount() const

{
  return STRAIN_COUNTS[rank_];
}

//-----------------------------------------------------------------------
//   stateName_
//-----------------------------------------------------------------------

const char* Material::stateName_

  (const ProblemType state)

{
  switch (state)
  {
  case PlaneStress:
    return "PLANE_STRESS";

  case AxiSymmetric:
    return "AXISYMMETRIC";

  default:
    return "PLANE_STRAIN";
  }
}

//=======================================================================
//   related functions
//=======================================================================

//-----------------------------------------------------------------------
//   newMaterial
//-----------------------------------------------------------------------

Ref<Material> newMaterial

  (const idx_t rank, const String& name, const Properties& conf,
   const Properties& props, const Properties& globdat)

{
  Properties matProps = props.getProps(name);
  Properties matConf  = conf.makeProps(name);

  Ref<Material> mat;
  String        type;
  idx_t         matRank = rank;

  matProps.get(type, "type");
  matConf.set("type", type);

  // The rank is taken from the mesh. An explicit 'rank' in the
  // material block is optional, but must agree with the mesh.

  if (matProps.find(matRank, "rank") && matRank != rank)
  {
    matProps.propertyError(
      "rank",
      String::format("material rank (%d) does not match mesh rank (%d)",
                     matRank, rank)
    );
  }

  matConf.set("rank", rank);

  if (type == "Hooke")
  {
    mat = newInstance<HookeMaterial>(rank, globdat);
  }
  else if (type == "TDepHooke")
  {
    mat = newInstance<TDepHookeMaterial>(rank, globdat);
  }
  else if (type == "BISO")
  {
    mat = newInstance<BisoMaterial>(rank, globdat);
  }
  else if (type == "MISO")
  {
    mat = newInstance<MisoMaterial>(rank, globdat);
  }
  else if (type == "BKIN")
  {
    mat = newInstance<BkinMaterial>(rank, globdat);
  }
  else if (type == "MKIN")
  {
    mat = newInstance<MkinMaterial>(rank, globdat);
  }
  else if (type == "Damage")
  {
    mat = newInstance<DamageMaterial>(rank, globdat);
  }
  else if (type == "NeoHooke")
  {
    if (rank != 2 && rank != 3)
    {
      matProps.propertyError(
        "type",
        String::format("NeoHooke requires a 2D or 3D mesh (rank = %d)",
                       rank)
      );
    }

    mat = newInstance<NeoHookeMaterial>(rank, globdat);
  }
  else if (type == "StVenantKirchhoff")
  {
    if (rank != 2 && rank != 3)
    {
      matProps.propertyError(
        "type",
        String::format("StVenantKirchhoff requires a 2D or 3D mesh "
                       "(rank = %d)", rank)
      );
    }

    mat = newInstance<StVenantKirchhoffMaterial>(rank, globdat);
  }
  else if (type == "BourdinPhase")
  {
    mat = newInstance<BourdinPhaseMaterial>(rank, globdat);
  }
  else if (type == "AmorPhase"         || type == "MiehePhase" ||
           type == "NeoHookePhase"     || type == "MooneyRivlinPhase")
  {
    if (rank != 2 && rank != 3)
    {
      matProps.propertyError(
        "type",
        type + String::format(" requires a 2D or 3D mesh (rank = %d)",
                              rank)
      );
    }

    if      (type == "AmorPhase")
    {
      mat = newInstance<AmorPhaseMaterial>(rank, globdat);
    }
    else if (type == "MiehePhase")
    {
      mat = newInstance<MiehePhaseMaterial>(rank, globdat);
    }
    else if (type == "NeoHookePhase")
    {
      mat = newInstance<NeoHookePhaseMaterial>(rank, globdat);
    }
    else
    {
      mat = newInstance<MooneyRivlinPhaseMaterial>(rank, globdat);
    }
  }
  else
  {
    matProps.propertyError(
      "type",
      "invalid material: " + type + " (should be Hooke, TDepHooke, "
      "BISO, MISO, BKIN, MKIN, Damage, NeoHooke, StVenantKirchhoff, "
      "BourdinPhase, AmorPhase, MiehePhase, NeoHookePhase or MooneyRivlinPhase)"
    );
  }

  return mat;
}
