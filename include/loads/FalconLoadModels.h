/** @file FalconLoadModels.h
 *  @brief Registers the load models of eagle with the jive
 *         ModelFactory.
 *
 *  Call declareFalconLoadModels() once from main(), before the model
 *  tree is built from the input file. After that, the models can be
 *  used through their type name in a `.pro` file:
 *
 *  | Type name     | Class       | Load                                       |
 *  |---------------|-------------|--------------------------------------------|
 *  | `SurfaceLoad` | SurfaceLoad | pressure normal to the element faces       |
 *  | `BodyLoad`    | BodyLoad    | gravity and centrifugal (rotation) forces  |
 *
 *  Both derive from ElementLoad; see SurfaceLoad.h and BodyLoad.h for
 *  the input.
 *
 *  Updates (when, what and who)
 *     - [07 December 2026] Created. (RB)
 */

#ifndef FALCON_LOAD_MODELS_H
#define FALCON_LOAD_MODELS_H


//-----------------------------------------------------------------------
//   public functions
//-----------------------------------------------------------------------

/**
 * @brief Declare all load models of eagle (`SurfaceLoad`, `BodyLoad`).
 */
void  declareFalconLoadModels ();

#endif
