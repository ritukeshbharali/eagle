/** @file FalconStepperModules.cpp
 *  @brief Registers the (time) stepping modules of eagle.
 *
 *  To add a module, call its declare function from
 *  declareFalconStepperModules().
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
