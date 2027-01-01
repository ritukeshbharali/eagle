/** @file main.cpp
 *  @brief Main program of eagle.
 *
 *  Registers the models, materials, modules and solvers of jive and
 *  eagle, and builds the chain of modules that is run. The modules in
 *  `extraModules` of the `.pro` file are added to this chain.
 *
 *  Compiled with WITH_PETSC (`make opt PETSC=1`) for the PETSc linear
 *  solvers, with WITH_PARDISO (`make opt PARDISO=1`) for Intel oneMKL
 *  PARDISO, with OSX (set by the makefile on macOS) for Apple
 *  Accelerate, and with WITH_MPI (`make opt MPI=1`) for parallel runs.
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 *     - [19 December 2026] PETSc linear solvers (WITH_PETSC). (RB)
 *     - [20 December 2026] Intel oneMKL PARDISO (WITH_PARDISO). (RB)
 *     - [20 December 2026] Poromechanics models. (RB)
 *     - [22 December 2026] Apple Accelerate (OSX). (RB)
 *     - [26 December 2026] MPI is stopped after a run on one process on
 *       macOS. (RB)
 */

/* Include jem and jive headers */

#include <jive/app/ChainModule.h>
#include <jive/app/ControlModule.h>
#include <jive/app/OutputModule.h>
#include <jive/app/ReportModule.h>
#include <jive/app/Application.h>
#include <jive/app/InfoModule.h>
#include <jive/app/SampleModule.h>
#include <jive/app/UserconfModule.h>
#include <jive/geom/declare.h>
#include <jive/model/declare.h>
#include <jive/femodel/declare.h>
#include <jive/fem/declare.h>
#include <jive/fem/InputModule.h>
#include <jive/fem/InitModule.h>
#include <jive/fem/ShapeModule.h>
#include <jive/algebra/declare.h>
#include <jive/implict/declare.h>
#include <jive/app/declare.h>
#include <jive/gl/declare.h>
#include <jive/gl/DisplayModule.h>
#include <jive/gl/FemViewModule.h>
#include <jive/gl/GraphModule.h>

/* Include MPI relevant modules */

#if defined(WITH_MPI)
#include <cstdlib>
#include <mpi.h>
#include <jive/fem/MPInputModule.h>
#include <jive/fem/PartitionModule.h>
#endif

/* Include Falcon models */

#include "constraints/FalconConstraintModels.h"   // Constraints
#include "fem/research/solidmech/FalconSolidMechModels.h"  // Solid Mechanics
#include "fem/research/poromech/FalconPoroMechModels.h"    // Poromechanics
#include "fem/commercial/solidmech/CommercialSolidMechModels.h"  // Solid Mechanics (commercial)
#include "io/models/FalconIOModels.h"             // Input-Output
#include "loads/FalconLoadModels.h"               // Loads

/* Include Falcon modules */

#include "io/modules/FalconIOModules.h"             // Input-Output
#include "solvers/implicit/BFGSModule.h"            // BFGS solver
#include "solvers/implicit/FlexArclenModule.h"      // Flexible arc-length solver
#include "steppers/FalconStepperModules.h"           // Steppers

/* Include linear solvers (external libraries) */

#if defined(WITH_SLEPC)
#include "solvers/eigen/ModalModule.h"          // SLEPc
#endif

#if defined(WITH_PETSC)
#include "solvers/linear/PetscSolver.h"             // PETSc
#endif

#if defined(WITH_PARDISO)
#include "solvers/linear/PardisoSolver.h"           // Intel oneMKL PARDISO
#endif

#if defined(OSX)
#include "solvers/linear/AppleAccelerateSolver.h"   // Apple Accelerate
#endif

using namespace jem;

using jive::app::Application;
using jive::app::Module;
using jive::app::ChainModule;
using jive::app::OutputModule;
using jive::app::InfoModule;
using jive::app::ControlModule;
using jive::app::ReportModule;
using jive::app::SampleModule;
using jive::app::UserconfModule;
using jive::fem::InputModule;
using jive::fem::InitModule;
using jive::fem::ShapeModule;
using jive::gl::FemViewModule;
using jive::gl::GraphModule;
using jive::gl::DisplayModule;

#if defined(WITH_MPI)
using jive::fem::MPInputModule;
using jive::fem::PartitionModule;
#endif

//-----------------------------------------------------------------------
//   mainModule
//-----------------------------------------------------------------------


/**
 * @brief Register all types and create the module chain.
 *
 * @return The chain, wrapped in a ReportModule
 */
Ref<Module> mainModule()
{
  Ref<ChainModule>    chain = newInstance<ChainModule> ();
  Ref<ControlModule>  ctrl;

  /*
   * Declare internal shapes, models and matrix builders. These
   * functions essentially store pointers to construction functions
   * that are called when Jive needs to create a shape, model or
   * matrix builder of a particular type.
   */

  jive::geom::   declareIShapes();
  jive::geom::   declareShapes();
  jive::model::  declareModels();
  jive::fem::    declareMBuilders();
  jive::implict::declareModels();
  jive::algebra::declareMBuilders();
  jive::femodel::declareModels();

  /* Declare Falcon Models */

  declareFalconConstraintModels();
  declareFalconSolidMechModels();
  declareFalconPoroMechModels();
  declareCommercialSolidMechModels();
  declareFalconIOModels();
  declareFalconLoadModels();

  /* Declare Falcon Modules */

  declareFalconIOModules();
  jive::implict::BFGSModule::declare();
  FlexArclenModule::declare();
  declareFalconStepperModules();

  /* Declare linear solvers (external libraries) */

#if defined(WITH_PETSC)
  jive::solver::PetscSolver::declare();
#endif

#if defined(WITH_SLEPC)
  ModalModule::declare();
#endif

#if defined(WITH_PARDISO)
  jive::solver::PardisoSolver::declare();
#endif

#if defined(OSX)
  jive::solver::AppleAccelerateSolver::declare();
#endif

  /* Declare all dynamically added modules in *.pro file,
   * not known at compile time.
   */

  jive::app     ::declareModules();
  jive::implict ::declareModules();
  jive::gl      ::declareModules();

  // --------------------------------------------------------------
  //  add default modules
  // --------------------------------------------------------------

#if defined(WITH_MPI)
  chain->pushBack(newInstance<MPInputModule> ());
  chain->pushBack(newInstance<PartitionModule> ());
#endif

  chain->pushBack(newInstance<InputModule> ());
  chain->pushBack(newInstance<ShapeModule> ());
  chain->pushBack(newInstance<InitModule> ());
  chain->pushBack(newInstance<InfoModule> ());

  // --------------------------------------------------------------
  // add user-defined modules
  // --------------------------------------------------------------

  chain->pushBack(newInstance<UserconfModule> ("extraModules"));

  // --------------------------------------------------------------
  // add control and report modules
  // --------------------------------------------------------------

  // The ControlModule controls when the program stops.

  ctrl = newInstance<ControlModule> (
           "control",
           NIL,
           ControlModule::FG_MODE
         );

  ctrl ->runWhile("i > 0");
  chain->pushBack(ctrl);

  // Wrap chain module in a ReportModule that prints some
  // overall information about the current calculation.

#if defined(OSX)
  return newInstance<DisplayModule> (newInstance<ReportModule> ("report", chain));
#else
  return newInstance<ReportModule> ("report", chain);
#endif

}


//-----------------------------------------------------------------------
//   finalizeMPI
//-----------------------------------------------------------------------

#if defined(WITH_MPI) && defined(OSX)

/// @brief Stop MPI at the exit of a run on one process.
///
/// On macOS the DisplayModule then runs the calculation in a second thread,
/// which ends the program with std::exit(). MPI would not be stopped, and
/// mpiexec would report an error. With more processes the DisplayModule is
/// not active. MPI is then stopped by Jem, or aborted after an error.
static void finalizeMPI()
{
  int  started = 0;
  int  stopped = 0;
  int  size    = 0;

  MPI_Initialized(&started);
  MPI_Finalized  (&stopped);

  if (started && ! stopped)
  {
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    if (size == 1)
    {
      MPI_Finalize();
    }
  }
}

#endif


//-----------------------------------------------------------------------
//   main
//-----------------------------------------------------------------------


/// @brief Run the program; the first argument is the `.pro` file.
int main(int argc, char** argv)
{
#if defined(WITH_MPI) && defined(OSX)
  std::atexit(finalizeMPI);
#endif

#if defined(WITH_MPI)
  return Application::pexec(argc, argv, & mainModule);
#else
  return Application::exec(argc, argv, & mainModule);
#endif
}
