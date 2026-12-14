/** @file FalconIOModels.cpp
 *  @brief Registers the input/output models of eagle.
 *
 *  To add a model, declare its `declareXxxModel()` function in
 *  FalconIOModels.h and call it from declareFalconIOModels().
 */

#include "io/models/FalconIOModels.h"


//-----------------------------------------------------------------------
//   declareFalconIOModels
//-----------------------------------------------------------------------

void declareFalconIOModels()
{
  declareLodiModel();
}
