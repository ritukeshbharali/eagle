/** @file PhaseFractureMaterial.cpp
 *  @brief Base class of the phase-field fracture materials.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [05 December 2026] Ported from falcon; see
 *       PhaseFractureMaterial.h. (RB)
 */

#include <jem/base/Array.h>
#include <jem/util/Properties.h>

#include "materials/research/phasefield/PhaseFractureMaterial.h"
#include "util/Constants.h"

using namespace jem;

//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------

PhaseFractureMaterial::PhaseFractureMaterial

  (const idx_t       rank,
   const Properties& globdat,
   const Kinematics  kinematics)

    : Material(rank, globdat, kinematics)

{
  const idx_t n = STRAIN_COUNTS[rank];

  stressN_.resize(n);
  stiffP_ .resize(n, n);
  stiffN_ .resize(n, n);

  stressN_ = 0.0;
  stiffP_  = 0.0;
  stiffN_  = 0.0;
}


PhaseFractureMaterial::~PhaseFractureMaterial()
{}


//-----------------------------------------------------------------------
//   update
//-----------------------------------------------------------------------

void PhaseFractureMaterial::update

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
  updateSplit(stress, stressN_, stiffP_, stiffN_, strain, ipoint);

  stress += stressN_;
  stiff   = stiffP_ + stiffN_;
}


//-----------------------------------------------------------------------
//   updateDegraded
//-----------------------------------------------------------------------

double PhaseFractureMaterial::updateDegraded

  (Vector&       stress,
   Matrix&       stiff,
   Vector&       stressP,
   const Vector& strain,
   const double  gphi,
   const idx_t   ipoint)

{
  const double psi =
    updateSplit(stressP, stressN_, stiffP_, stiffN_, strain, ipoint);

  stress = gphi * stressP + stressN_;
  stiff  = gphi * stiffP_ + stiffN_;

  return psi;
}


//-----------------------------------------------------------------------
//   rejectPlaneStress_
//-----------------------------------------------------------------------

void PhaseFractureMaterial::rejectPlaneStress_

  (const Properties& props,
   const char*       type) const

{
  if (rank_ == 2 && state_ == PlaneStress)
  {
    props.propertyError(
      STATE_PROP,
      String(type) + " supports PLANE_STRAIN and AXISYMMETRIC in 2D"
    );
  }
}
