/** @file FalconIOModels.h
 *  @brief Registers the input/output models of eagle with the jive
 *         ModelFactory.
 *
 *  Call declareFalconIOModels() once from main(), before the model
 *  tree is built from the input file. After that, the models can be
 *  used through their type name in a `.pro` file:
 *
 *  | Type name | Class     | Purpose                                        |
 *  |-----------|-----------|------------------------------------------------|
 *  | `Lodi`    | LodiModel | Collects the load and displacement of node groups |
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */

#ifndef FALCON_IO_MODELS_H
#define FALCON_IO_MODELS_H


//-----------------------------------------------------------------------
//   public functions
//-----------------------------------------------------------------------

/**
 * @brief Declare all input/output models of eagle.
 *
 * Calls the declare function of every model listed in this file.
 */
void  declareFalconIOModels();

/**
 * @brief Declare the `Lodi` (load-displacement) model type (LodiModel).
 */
void  declareLodiModel();

#endif
