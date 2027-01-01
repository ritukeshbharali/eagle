/** @file FalconSolidMechModels.h
 *  @brief Registers the solid mechanics finite element models of eagle
 *         with the jive ModelFactory.
 *
 *  Call declareFalconSolidMechModels() once from main(), before the
 *  model tree is built from the input file. After that, the models can
 *  be used through their type name in a `.pro` file:
 *
 *  | Type name                  | Class                         | Kinematics   |
 *  |----------------------------|-------------------------------|--------------|
 *  | `SmallStrainContinuum`     | SmallStrainContinuumModel     | small strain |
 *  | `TotalLagrangianContinuum` | TotalLagrangianContinuumModel | large strain |
 *  | `GradientDamage`           | GradientDamageModel           | small strain |
 *  | `PhaseFracture`            | PhaseFractureModel            | small or large strain |
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */

#ifndef FALCON_SOLID_MECH_MODELS_H
#define FALCON_SOLID_MECH_MODELS_H


//-----------------------------------------------------------------------
//   public functions
//-----------------------------------------------------------------------

/**
 * @brief Declare all solid mechanics models of eagle.
 *
 * Calls the declare function of every model listed in this file.
 */
void  declareFalconSolidMechModels();

/// @brief Declare the `SmallStrainContinuum` model type.
void  declareSmallStrainContinuumModel();

/// @brief Declare the `TotalLagrangianContinuum` model type.
void  declareTotalLagrangianContinuumModel();

/// @brief Declare the `GradientDamage` model type.
void  declareGradientDamageModel();

/// @brief Declare the `PhaseFracture` model type.
void  declarePhaseFractureModel();

#endif
