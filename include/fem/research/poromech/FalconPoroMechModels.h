/** @file FalconPoroMechModels.h
 *  @brief Registers the poromechanics finite element models of eagle
 *         with the jive ModelFactory.
 *
 *  Call declareFalconPoroMechModels() once from main(), before the
 *  model tree is built from the input file. After that, the models can
 *  be used through their type name in a `.pro` file:
 *
 *  | Type name                 | Class                        | Fields          |
 *  |---------------------------|------------------------------|-----------------|
 *  | `SaturatedPorous`         | SaturatedPorousModel         | u, p            |
 *  | `SaturatedPorousFracture` | SaturatedPorousFractureModel | u, p, phi       |
 *  | `MoistureFracture`        | MoistureFractureModel        | u, dw, phi      |
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [20 December 2026] First version in the eagle repository. (RB)
 *     - [21 December 2026] Added MoistureFracture. (RB)
 */

#ifndef FALCON_PORO_MECH_MODELS_H
#define FALCON_PORO_MECH_MODELS_H


//-----------------------------------------------------------------------
//   public functions
//-----------------------------------------------------------------------

/**
 * @brief Declare all poromechanics models of eagle.
 *
 * Calls the declare function of every model listed in this file.
 */
void  declareFalconPoroMechModels();

/// @brief Declare the `SaturatedPorous` model type.
void  declareSaturatedPorousModel();

/// @brief Declare the `SaturatedPorousFracture` model type.
void  declareSaturatedPorousFractureModel();

/// @brief Declare the `MoistureFracture` model type.
void  declareMoistureFractureModel();

#endif
