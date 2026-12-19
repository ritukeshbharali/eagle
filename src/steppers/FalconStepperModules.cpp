/** @file FalconStepperModules.cpp
 *  @brief Registers the (time) stepping modules of eagle.
 *
 *  To add a module, call its declare function from
 *  declareFalconStepperModules().
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */

#include "steppers/FalconStepperModules.h"
#include "steppers/AdaptiveSteppingModule.h"


//-----------------------------------------------------------------------
//   declareFalconStepperModules
//-----------------------------------------------------------------------

void declareFalconStepperModules     ()
{
  AdaptiveSteppingModule::declare    ();
}
