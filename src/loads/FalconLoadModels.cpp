/** @file FalconLoadModels.cpp
 *  @brief Implementation of declareFalconLoadModels().
 *
 *  Updates (when, what and who)
 *     - [07 December 2026] Created. (RB)
 */

#include "loads/FalconLoadModels.h"
#include "loads/SurfaceLoad.h"
#include "loads/BodyLoad.h"


//-----------------------------------------------------------------------
//   declareFalconLoadModels
//-----------------------------------------------------------------------

void declareFalconLoadModels ()
{
  SurfaceLoad::declare ();
  BodyLoad   ::declare ();
}
