/** @file FalconIOModules.h
 *  @brief Registers the input/output modules of eagle with the jive
 *         ModuleFactory.
 *
 *  Call declareFalconIOModules() once from main(), before the module
 *  chain is built from the input file. After that, the modules can be
 *  used through their type name in a `.pro` file:
 *
 *  | Type name  | Class          | Purpose                               |
 *  |------------|----------------|---------------------------------------|
 *  | `Paraview` | ParaviewModule | Writes `.vtu` files and a `.pvd` index |
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */

#ifndef FALCON_IO_MODULES_H
#define FALCON_IO_MODULES_H


//-----------------------------------------------------------------------
//   public functions
//-----------------------------------------------------------------------

/**
 * @brief Declare all input/output modules of eagle.
 *
 * Calls the declare function of every module listed in this file.
 */
void  declareFalconIOModules();

/**
 * @brief Declare the `Paraview` module type (ParaviewModule).
 */
void  declareParaviewModule();

#endif
