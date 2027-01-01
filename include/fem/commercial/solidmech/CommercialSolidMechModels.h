/** @file CommercialSolidMechModels.h
 *  @brief Registers the commercial-style solid mechanics
 *         finite element models of eagle with the jive ModelFactory.
 *
 *  Call declareCommercialSolidMechModels() once from main(), before the
 *  model tree is built from the input file. After that, the models can
 *  be used through their type name in a `.pro` file:
 *
 *  | Type name                  | Class                         | Kinematics   |
 *  |----------------------------|-------------------------------|--------------|
 *  | `TDepSmallStrainContinuum` | TDepSmallStrainContinuumModel | small strain, nodal temperature tables |
 *  | `TDepUpdatedLagrangianContinuum` | TDepUpdatedLagrangianContinuumModel | large strain (Hencky strain, Cauchy stress), nodal temperature tables |
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 *     - [30 December 2026] TDepUpdatedLagrangianContinuum. (RB)
 */

#ifndef COMMERCIAL_SOLID_MECH_MODELS_H
#define COMMERCIAL_SOLID_MECH_MODELS_H

//-----------------------------------------------------------------------
//   public functions
//-----------------------------------------------------------------------

/**
 * @brief Declare all commercial-style solid mechanics models of eagle.
 *
 * Calls the declare function of every model listed in this file.
 */
void  declareCommercialSolidMechModels();

/// @brief Declare the `TDepSmallStrainContinuum` model type.
void  declareTDepSmallStrainContinuumModel();

/// @brief Declare the `TDepUpdatedLagrangianContinuum` model type.
void  declareTDepUpdatedLagrangianContinuumModel();

#endif
