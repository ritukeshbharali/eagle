/** @file CommercialSolidMechModels.cpp
 *  @brief Registers the commercial-style solid mechanics finite element
 *         models of eagle.
 *
 *  To add a model, declare its `declareXxxModel()` function in
 *  CommercialSolidMechModels.h and call it from
 *  declareCommercialSolidMechModels().
 */

#include "fem/commercial/solidmech/CommercialSolidMechModels.h"

//-----------------------------------------------------------------------
//   declareCommercialSolidMechModels
//-----------------------------------------------------------------------

void declareCommercialSolidMechModels()
{
  declareTDepSmallStrainContinuumModel();
}
