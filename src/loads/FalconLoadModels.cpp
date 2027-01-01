/** @file FalconLoadModels.cpp
 *  @brief Implementation of declareFalconLoadModels().
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [07 December 2026] Created. (RB)
 *     - [20 December 2026] Neumann. (RB)
 *     - [21 December 2026] Neumann renamed to LineLoad. (RB)
 */

#include "loads/FalconLoadModels.h"
#include "loads/SurfaceLoad.h"
#include "loads/BodyLoad.h"
#include "loads/LineLoad.h"


//-----------------------------------------------------------------------
//   declareFalconLoadModels
//-----------------------------------------------------------------------

void declareFalconLoadModels ()
{
  SurfaceLoad::declare ();
  BodyLoad   ::declare ();
  LineLoad   ::declare ();
}
