/** @file FalconConstraintModels.h
 *  @brief Registers the constraint models of eagle with the jive ModelFactory.
 *
 *  Call declareFalconConstraintModels() once from main(), before the
 *  model tree is built from the input file. After that, the models can
 *  be used through their type name in a `.pro` file:
 *
 *  | Type name    | Class           | Purpose                                  |
 *  |--------------|-----------------|------------------------------------------|
 *  | `Dirichlet`  | DirichletModel  | Prescribed, incrementally applied values |
 *  | `DispArclen` | DispArclenModel | Displacement or dissipation based arc-length control (with `FlexArclen`) |
 *  | `ConstLoadArclen` | ConstLoadArclenModel | Arc-length control with a constant load; the time step is scaled (with `FlexArclen`, `timeStepBased = true`) |
 *  | `PeriodicityConstraints` | PeriodicityConstraintsModel | Periodic boundary conditions, cyclic symmetry and other ties u_a = H u_b + L |
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 *     - [20 December 2026] ConstLoadArclen. (RB)
 *     - [29 December 2026] PeriodicityConstraints. (RB)
 */

#ifndef FALCON_CONSTRAINT_MODELS_H
#define FALCON_CONSTRAINT_MODELS_H


//-----------------------------------------------------------------------
//   public functions
//-----------------------------------------------------------------------

/**
 * @brief Declare all constraint models of eagle.
 *
 * Calls the declare function of every model listed in this file.
 */
void  declareFalconConstraintModels();

/**
 * @brief Declare the `Dirichlet` model type (DirichletModel).
 */
void  declareDirichletModel();

/**
 * @brief Declare the `DispArclen` model type (DispArclenModel).
 */
void  declareDispArclenModel();

/**
 * @brief Declare the `ConstLoadArclen` model type (ConstLoadArclenModel).
 */
void  declareConstLoadArclenModel();

/**
 * @brief Declare the `PeriodicityConstraints` model type
 *        (PeriodicityConstraintsModel).
 */
void  declarePeriodicityConstraintsModel();

#endif
