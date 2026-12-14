/** @file FalconConstraintModels.cpp
 *  @brief Registers the constraint models of eagle.
 *
 *  To add a constraint model, declare its `declareXxxModel()` function
 *  in FalconConstraintModels.h and call it from
 *  declareFalconConstraintModels().
 */

#include "constraints/FalconConstraintModels.h"


//-----------------------------------------------------------------------
//   declareFalconConstraintModels
//-----------------------------------------------------------------------

void declareFalconConstraintModels()
{
  declareDirichletModel();
  declareDispArclenModel();
}
