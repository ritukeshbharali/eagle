/** @file FalconConstraintModels.cpp
 *  @brief Registers the constraint models of eagle.
 *
 *  To add a constraint model, declare its `declareXxxModel()` function
 *  in FalconConstraintModels.h and call it from
 *  declareFalconConstraintModels().
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */

#include "constraints/FalconConstraintModels.h"


//-----------------------------------------------------------------------
//   declareFalconConstraintModels
//-----------------------------------------------------------------------

void declareFalconConstraintModels()
{
  declareDirichletModel();
  declareDispArclenModel();
  declareConstLoadArclenModel();
  declarePeriodicityConstraintsModel();
}
