/** @file FalconSolidMechModels.cpp
 *  @brief Registers the solid mechanics finite element models of eagle.
 *
 *  To add a model, declare its `declareXxxModel()` function in
 *  FalconSolidMechModels.h and call it from
 *  declareFalconSolidMechModels().
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */

#include "fem/research/solidmech/FalconSolidMechModels.h"


//-----------------------------------------------------------------------
//   declareFalconSolidMechModels
//-----------------------------------------------------------------------

void declareFalconSolidMechModels()
{
  declareSmallStrainContinuumModel();
  declareTotalLagrangianContinuumModel();
  declareGradientDamageModel();
  declarePhaseFractureModel();
}
