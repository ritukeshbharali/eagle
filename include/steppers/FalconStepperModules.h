/** @file FalconStepperModules.h
 *  @brief Registers the (time) stepping modules of eagle with the jive
 *         ModuleFactory.
 *
 *  Call declareFalconStepperModules() once from main(), before the
 *  module chain is built from the input file. After that, the modules
 *  can be used through their type name in a `.pro` file:
 *
 *  | Type name          | Class                  | Step size control |
 *  |--------------------|------------------------|-------------------|
 *  | `AdaptiveStepping` | AdaptiveSteppingModule | Reduced on failure; after each step adapted by the `adaptivity` type: `adaptive` (default), `crisfield`, `reduce` or `fixed` |
 *
 *  The module wraps another solver module (for example `Nonlin`),
 *  given in its `solver` sub-property. See AdaptiveSteppingModule.h.
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */

#ifndef FALCON_STEPPER_MODULES_H
#define FALCON_STEPPER_MODULES_H


//-----------------------------------------------------------------------
//   public functions
//-----------------------------------------------------------------------

/**
 * @brief Declare all stepping modules of eagle.
 *
 * Calls the declare function of every module listed in this file.
 */
void  declareFalconStepperModules        ();



#endif
