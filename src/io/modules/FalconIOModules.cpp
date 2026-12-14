/** @file FalconIOModules.cpp
 *  @brief Registers the input/output modules of eagle.
 *
 *  To add a module, declare its `declareXxxModule()` function in
 *  FalconIOModules.h and call it from declareFalconIOModules().
 */

#include "io/modules/FalconIOModules.h"


//-----------------------------------------------------------------------
//   declareFalconIOModules
//-----------------------------------------------------------------------

void declareFalconIOModules()
{
  declareParaviewModule();
}
