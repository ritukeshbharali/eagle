/** @file FalconPoroMechModels.cpp
 *  @brief Registers the poromechanics finite element models of eagle.
 *
 *  To add a model, declare its `declareXxxModel()` function in
 *  FalconPoroMechModels.h and call it from
 *  declareFalconPoroMechModels().
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [20 December 2026] First version in the eagle repository. (RB)
 *     - [21 December 2026] Added MoistureFracture. (RB)
 */

#include "fem/research/poromech/FalconPoroMechModels.h"


//-----------------------------------------------------------------------
//   declareFalconPoroMechModels
//-----------------------------------------------------------------------

void declareFalconPoroMechModels()
{
  declareSaturatedPorousModel();
  declareSaturatedPorousFractureModel();
  declareMoistureFractureModel();
}
