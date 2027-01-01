/** @file FalconLoadModels.h
 *  @brief Registers the load models of eagle with the jive
 *         ModelFactory.
 *
 *  Call declareFalconLoadModels() once from main(), before the model
 *  tree is built from the input file. After that, the models can be
 *  used through their type name in a `.pro` file:
 *
 *  | Type name     | Class       | Load                                                 |
 *  |---------------|-------------|------------------------------------------------------|
 *  | `SurfaceLoad` | SurfaceLoad | pressure normal to the element faces                 |
 *  | `BodyLoad`    | BodyLoad    | gravity and centrifugal (rotation) forces            |
 *  | `LineLoad`    | LineLoad    | constant load on every DOF type of boundary elements |
 *
 *  SurfaceLoad and BodyLoad derive from ElementLoad; see SurfaceLoad.h,
 *  BodyLoad.h and LineLoad.h for the input.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [07 December 2026] Created. (RB)
 *     - [20 December 2026] Neumann. (RB)
 *     - [21 December 2026] Neumann renamed to LineLoad. (RB)
 */

#ifndef FALCON_LOAD_MODELS_H
#define FALCON_LOAD_MODELS_H


//-----------------------------------------------------------------------
//   public functions
//-----------------------------------------------------------------------

/**
 * @brief Declare all load models of eagle (`SurfaceLoad`, `BodyLoad`, `LineLoad`).
 */
void  declareFalconLoadModels ();

#endif
