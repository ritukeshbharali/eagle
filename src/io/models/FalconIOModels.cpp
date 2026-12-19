/** @file FalconIOModels.cpp
 *  @brief Registers the input/output models of eagle.
 *
 *  To add a model, declare its `declareXxxModel()` function in
 *  FalconIOModels.h and call it from declareFalconIOModels().
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */

#include "io/models/FalconIOModels.h"


//-----------------------------------------------------------------------
//   declareFalconIOModels
//-----------------------------------------------------------------------

void declareFalconIOModels()
{
  declareLodiModel();
}
