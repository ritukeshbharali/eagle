/** @file FalconIOModules.cpp
 *  @brief Registers the input/output modules of eagle.
 *
 *  To add a module, declare its `declareXxxModule()` function in
 *  FalconIOModules.h and call it from declareFalconIOModules().
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */

#include "io/modules/FalconIOModules.h"


//-----------------------------------------------------------------------
//   declareFalconIOModules
//-----------------------------------------------------------------------

void declareFalconIOModules()
{
  declareParaviewModule();
}
