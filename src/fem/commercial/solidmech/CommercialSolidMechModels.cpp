/** @file CommercialSolidMechModels.cpp
 *  @brief Registers the commercial-style solid mechanics finite element
 *         models of eagle.
 *
 *  To add a model, declare its `declareXxxModel()` function in
 *  CommercialSolidMechModels.h and call it from
 *  declareCommercialSolidMechModels().
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */

#include "fem/commercial/solidmech/CommercialSolidMechModels.h"

//-----------------------------------------------------------------------
//   declareCommercialSolidMechModels
//-----------------------------------------------------------------------

void declareCommercialSolidMechModels()
{
  declareTDepSmallStrainContinuumModel();
  declareTDepUpdatedLagrangianContinuumModel();
}
