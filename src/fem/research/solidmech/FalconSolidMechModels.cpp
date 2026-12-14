/** @file FalconSolidMechModels.cpp
 *  @brief Registers the solid mechanics finite element models of eagle.
 *
 *  To add a model, declare its `declareXxxModel()` function in
 *  FalconSolidMechModels.h and call it from
 *  declareFalconSolidMechModels().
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
