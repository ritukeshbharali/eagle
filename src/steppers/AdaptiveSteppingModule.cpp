/** @file AdaptiveSteppingModule.cpp
 *  @brief Implementation of AdaptiveSteppingModule ((time) stepping
 *         with an adaptive step size).
 *
 *  The rules and the input properties are described in
 *  AdaptiveSteppingModule.h.
 *
 *  Authors: F.P. van der Meer (TU Delft)
 *           E.C. Simons (TU Delft)
 *           R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [07 December 2026] Adaptivity types, and ReduceSteppingModule
 *       merged into this class; see AdaptiveSteppingModule.h. (RB)
 */

#include <cmath>

#include <jem/base/Exception.h>
#include <jem/base/IllegalInputException.h>
#include <jem/base/System.h>
#include <jem/base/limits.h>
#include <jem/io/FileWriter.h>
#include <jem/io/Writer.h>
#include <jem/util/Properties.h>
#include <jive/app/ModuleFactory.h>
#include <jive/implict/Names.h>
#include <jive/implict/SolverInfo.h>
#include <jive/util/Globdat.h>
#include <jive/util/utilities.h>

#include "steppers/AdaptiveSteppingModule.h"
#include "util/XNames.h"


using jem::idx_t;
using jem::max;
using jem::min;
using jem::newInstance;
using jem::print;
using jem::Ref;
using jem::String;
using jem::System;
using jem::io::endl;
using jem::util::Properties;
using jive::app::Module;
using jive::implict::SolverInfo;
using jive::implict::SolverModule;
using jive::util::Globdat;
using jive::util::joinNames;


//=======================================================================
//   class AdaptiveSteppingModule
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char* AdaptiveSteppingModule::TYPE_NAME          = "AdaptiveStepping";

const char* AdaptiveSteppingModule::SOLVER_PROP        = "solver";
const char* AdaptiveSteppingModule::START_INCR_PROP    = "startIncr";
const char* AdaptiveSteppingModule::MIN_INCR_PROP      = "minIncr";
const char* AdaptiveSteppingModule::MAX_INCR_PROP      = "maxIncr";
const char* AdaptiveSteppingModule::REDUCTION_PROP     = "reduction";
const char* AdaptiveSteppingModule::OPT_ITER_PROP      = "optIter";
const char* AdaptiveSteppingModule::TRY_LARGER_PROP    = "tryLarger";
const char* AdaptiveSteppingModule::REDUCE_STEP_PROP   = "reduceStep";
const char* AdaptiveSteppingModule::TIME_MAX_PROP      = "timeMax";
const char* AdaptiveSteppingModule::WRITE_STATS_PROP   = "writeStats";
const char* AdaptiveSteppingModule::STATS_FILE_PROP    = "statsFile";
const char* AdaptiveSteppingModule::STRICT_PROP        = "strict";
const char* AdaptiveSteppingModule::ADAPTIVITY_PROP    = "adaptivity";
const char* AdaptiveSteppingModule::EXPONENT_PROP      = "exponent";

// Input names of the Adaptivity values, in the order of the enum

const char* AdaptiveSteppingModule::ADAPTIVITY_NAMES[] =
{
  "adaptive",
  "crisfield",
  "reduce",
  "fixed"
};


//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------

AdaptiveSteppingModule::AdaptiveSteppingModule

  ( const String&             name,
    const Ref<SolverModule>&  solver ) :

    Super         ( name   ),
    solver_       ( solver ),

    adaptivity_   ( ADAPTIVE ),
    exponent_     ( 0.5    ),

    startIncr_    ( 1.0    ),
    minIncr_      ( 1.0e-3 ),
    maxIncr_      ( 1.0    ),
    reduction_    ( 0.45   ),
    optIter_      ( 5      ),
    tryLarger_    ( true   ),
    timeMax_      ( 1.0e99 ),
    writeStats_   ( false  ),
    statsFile_    ( "flex.stats" ),

    increment_    ( 1.0    ),
    increment0_   ( 0.0    ),
    sentIncr_     ( -1.0   ),
    maxIncrTried_ ( 0.0    ),
    maxNIter_     ( 0      ),
    nContinues_   ( 0      ),
    triedSmall_   ( false  ),
    terminate_    ( false  ),
    scale_        ( 1.0    ),

    nRunTotal_    ( 0 ),
    nCommTotal_   ( 0 ),
    nCancTotal_   ( 0 ),
    nContTotal_   ( 0 ),
    nCancCont_    ( 0 ),
    nIterTotal_   ( 0 ),
    nIterCont_    ( 0 )

{}


AdaptiveSteppingModule::~AdaptiveSteppingModule ()
{}


//-----------------------------------------------------------------------
//   init
//-----------------------------------------------------------------------

Module::Status AdaptiveSteppingModule::init

  ( const Properties&  conf,
    const Properties&  props,
    const Properties&  globdat )

{
  using jive::model::Model;

  model_ = Model::get ( globdat, getContext() );

  // TIME = 0 unless it is already set; OLD_TIME = TIME

  Globdat::initTime ( globdat );

  globdat.set ( XProps::ACCEPTED, false );

  terminate_    = false;
  sentIncr_     = -1.0;
  maxIncrTried_ = 0.0;
  maxNIter_     = 0;
  nContinues_   = 0;
  triedSmall_   = false;

  if ( writeStats_ )
  {
    using jem::io::PrintWriter;
    using jem::io::FileWriter;

    statOut_ = newInstance<PrintWriter> (
                 newInstance<FileWriter> ( statsFile_ )
               );

    statOut_->nformat.setFractionDigits ( 4 );
    statOut_->nformat.setIntegerWidth   ( 6 );
    statOut_->nformat.setScientific     ( true );

    *statOut_ << "   nRun  nComm  nCanc  nCont  nCaCo  nIter  CPU" << endl;

    cpuTimer_.start ();
  }

  // Also initializes the step number (Globdat::initStep)

  solver_->init ( conf, props, globdat );

  return OK;
}


//-----------------------------------------------------------------------
//   run
//-----------------------------------------------------------------------

Module::Status AdaptiveSteppingModule::run ( const Properties& globdat )
{
  using jem::Exception;
  using jem::IllegalInputException;

  // Stop requests from the previous step are handled here, so that the
  // output modules have written that step.

  if ( terminate_ )
  {
    System::out() << myName_ << " : a model asked to terminate; "
                  << "the run is stopped.\n";
    return EXIT;
  }

  // End time: stop, or shorten the last step to end at timeMax

  double  t0;

  globdat.get ( t0, Globdat::OLD_TIME );

  const double  ttol = 1.0e-12 * max ( 1.0, std::fabs( timeMax_ ) );

  if ( t0 >= timeMax_ - ttol )
  {
    System::out() << myName_ << " : reached the end time "
                  << timeMax_ << "; the run is stopped.\n";
    return EXIT;
  }

  if ( t0 + increment_ > timeMax_ - ttol )
  {
    increment_ = timeMax_ - t0;
  }

  // Set up and solve the step

  Properties  info = SolverInfo::get ( globdat );
  bool        converged = false;

  nRunTotal_++;

  info.clear   ();
  setStepSize_ ( globdat );

  Globdat::advanceTime ( increment_, globdat );
  solver_->advance     ( globdat );

  if ( nContinues_ == 0 )
  {
    maxIncrTried_ = max ( maxIncrTried_, increment_ );
  }

  try
  {
    solver_->solve ( info, globdat );

    converged = true;
  }
  catch ( const IllegalInputException& )
  {
    // An input error does not go away with a smaller step

    throw;
  }
  catch ( const Exception& ex )
  {
    System::out() << myName_ << " caught a solver exception:\n"
                  << "   " << ex.where() << "\n"
                  << "   " << ex.what()  << "\n\n";
  }

  // Number of iterations; not always set when the solver threw

  idx_t  iterCount = 0;

  info.find ( iterCount, SolverInfo::ITER_COUNT );

  maxNIter_    = max ( maxNIter_, iterCount );
  nIterTotal_ += iterCount;

  if ( nContinues_ > 0 )
  {
    nIterCont_ += iterCount;
  }

  // Ask the models whether to keep a converged solution
  // (eagle extension; see the description of SteppingModule.h)

  Properties  params;
  bool        discard = ! converged;
  bool        accept  = true;
  String      terminate;

  if ( converged )
  {
    model_->takeAction ( XActions::CHECK_COMMIT, params, globdat );

    params.find ( discard,   XActions::DISCARD   );
    params.find ( accept,    XActions::ACCEPT    );
    params.find ( terminate, XActions::TERMINATE );
  }

  // Failed or discarded: cancel and retry with another increment

  if ( discard )
  {
    globdat.set ( XProps::ACCEPTED, false );

    cancel_ ( globdat );

    if ( reduceStep_() )
    {
      System::out() << "Returning to the same load step "
                    << "with reduced step\n";
    }
    else if ( tryLarger_ && increaseStep_() )
    {
      System::out() << "Returning to the same load step "
                    << "with increased step\n";
    }
    else
    {
      System::out() << "\n*** " << myName_
                    << " is out of inspiration: the step failed with "
                    << "the smallest increment (" << minIncr_
                    << ") and no other increment is left to try.\n\n";
      return EXIT;
    }

    return OK;
  }

  // Converged: commit through the solver (jive's CHECK_COMMIT and
  // COMMIT). A step that a model does not accept is continued.

  if ( accept )
  {
    accept = solver_->commit ( globdat );
  }

  globdat.set ( XProps::ACCEPTED, accept );

  if ( ! accept )
  {
    continue_ ( params, globdat );

    return OK;
  }

  commit_ ( globdat );

  if ( terminate == "sure" )
  {
    System::out() << "Some model gave the terminate signal during "
                  << "checkCommit; " << myName_
                  << " stops after this step.\n";

    terminate_ = true;
  }

  return OK;
}


//-----------------------------------------------------------------------
//   shutdown
//-----------------------------------------------------------------------

void AdaptiveSteppingModule::shutdown ( const Properties& globdat )
{
  solver_->shutdown ( globdat );

  System::out() << myName_ << " statistics ..."
                << "\n... total # of runs: " << nRunTotal_
                << "\n... # of commits:    " << nCommTotal_
                << "\n... # of continues:  " << nContTotal_
                << "\n-------  ( of which     " << nCancCont_ << " were canceled.)"
                << "\n... # of cancels:    " << nCancTotal_
                << "\n..."
                << "\n... total # of iterations: " << nIterTotal_
                << "\n-------  ( of which " << nIterCont_ << " after continue.)"
                << endl;
}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

void AdaptiveSteppingModule::configure

  ( const Properties&  props,
    const Properties&  globdat )

{
  using jem::maxOf;

  Properties  myProps = props.findProps ( myName_ );
  double      dt;
  bool        strict;
  String      name;

  // Type of adaptivity

  if ( myProps.find( name, ADAPTIVITY_PROP ) )
  {
    idx_t  i = 0;

    for ( ; i < ADAPTIVITY_COUNT; i++ )
    {
      if ( name == ADAPTIVITY_NAMES[i] )
      {
        break;
      }
    }

    if ( i == ADAPTIVITY_COUNT )
    {
      myProps.propertyError (
        ADAPTIVITY_PROP,
        "unknown adaptivity `" + name + "'; should be adaptive, "
        "crisfield, reduce or fixed"
      );
    }

    adaptivity_ = (Adaptivity) i;
  }

  myProps.find ( startIncr_, START_INCR_PROP, 0.0, maxOf( startIncr_ ) );

  // Bounds

  if ( ! myProps.find( minIncr_, MIN_INCR_PROP, 0.0, maxOf( minIncr_ ) ) )
  {
    minIncr_ = 1.0e-3 * startIncr_;
  }

  if ( ! myProps.find( maxIncr_, MAX_INCR_PROP, 0.0, maxOf( maxIncr_ ) ) )
  {
    maxIncr_ = startIncr_;
  }

  // Parameters of the adaptivity types

  myProps.find ( optIter_,    OPT_ITER_PROP,    0,   maxOf( optIter_ ) );
  myProps.find ( exponent_,   EXPONENT_PROP,    0.0, maxOf( exponent_ ) );

  // optIter = 0 without 'adaptivity' (older inputs) means 'reduce'

  if ( optIter_ == 0 )
  {
    if ( ! myProps.contains( ADAPTIVITY_PROP ) )
    {
      adaptivity_ = REDUCE;
    }
    else if ( adaptivity_ == ADAPTIVE || adaptivity_ == CRISFIELD )
    {
      myProps.propertyError ( OPT_ITER_PROP, "must be positive" );
    }
  }

  // Larger steps after minIncr failed: by default only for 'adaptive'

  if ( ! myProps.find( tryLarger_, TRY_LARGER_PROP ) )
  {
    tryLarger_ = ( adaptivity_ == ADAPTIVE );
  }

  myProps.find ( reduction_,   REDUCTION_PROP   );
  myProps.find ( reduceSteps_, REDUCE_STEP_PROP );
  myProps.find ( timeMax_,     TIME_MAX_PROP    );
  myProps.find ( writeStats_,  WRITE_STATS_PROP );
  myProps.find ( statsFile_,   STATS_FILE_PROP  );

  // Read (and ignore) 'strict': the bounds are always enforced

  myProps.find ( strict, STRICT_PROP );

  if ( startIncr_ <= 0.0 )
  {
    myProps.propertyError ( START_INCR_PROP, "must be positive" );
  }

  if ( minIncr_ <= 0.0 || minIncr_ > maxIncr_ )
  {
    myProps.propertyError (
      MIN_INCR_PROP,
      "must be positive and not larger than maxIncr"
    );
  }

  if ( startIncr_ < minIncr_ || startIncr_ > maxIncr_ )
  {
    myProps.propertyError (
      START_INCR_PROP,
      "must lie between minIncr and maxIncr"
    );
  }

  if ( reduction_ <= 0.0 || reduction_ >= 1.0 )
  {
    myProps.propertyError ( REDUCTION_PROP, "must lie between 0 and 1" );
  }

  if ( adaptivity_ == CRISFIELD && exponent_ <= 0.0 )
  {
    myProps.propertyError ( EXPONENT_PROP, "must be positive" );
  }

  if ( myProps.find( dt, joinNames( SOLVER_PROP, "deltaTime" ) ) )
  {
    System::warn() << myName_ << " : solver.deltaTime is replaced by the "
                   << "increment of the stepping module" << endl;
  }

  solver_->configure ( props, globdat );

  increment_ = startIncr_;
  sentIncr_  = -1.0;
  scale_     = 1.0;
}


//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------

void AdaptiveSteppingModule::getConfig

  ( const Properties&  conf,
    const Properties&  globdat ) const

{
  Properties  myConf = conf.makeProps ( myName_ );

  myConf.set ( "type",           TYPE_NAME    );
  myConf.set ( ADAPTIVITY_PROP,  ADAPTIVITY_NAMES[adaptivity_] );

  switch ( adaptivity_ )
  {
  case ADAPTIVE:

    myConf.set ( OPT_ITER_PROP,    optIter_    );
    break;

  case CRISFIELD:

    myConf.set ( OPT_ITER_PROP,    optIter_    );
    myConf.set ( EXPONENT_PROP,    exponent_   );
    break;

  default:

    break;
  }

  myConf.set ( START_INCR_PROP,  startIncr_   );
  myConf.set ( MIN_INCR_PROP,    minIncr_     );
  myConf.set ( MAX_INCR_PROP,    maxIncr_     );
  myConf.set ( REDUCTION_PROP,   reduction_   );
  myConf.set ( TRY_LARGER_PROP,  tryLarger_   );
  // As an int array: Properties stores (and prints) Array<idx_t>
  // only as an opaque object

  jem::Array<int>  steps ( reduceSteps_.size() );

  for ( idx_t i = 0; i < steps.size(); i++ )
  {
    steps[i] = (int) reduceSteps_[i];
  }

  myConf.set ( REDUCE_STEP_PROP, steps );
  myConf.set ( TIME_MAX_PROP,    timeMax_     );
  myConf.set ( WRITE_STATS_PROP, writeStats_  );
  myConf.set ( STATS_FILE_PROP,  statsFile_   );

  solver_->getConfig ( conf, globdat );
}


//-----------------------------------------------------------------------
//   makeNew
//-----------------------------------------------------------------------

Ref<Module> AdaptiveSteppingModule::makeNew

  ( const String&      name,
    const Properties&  conf,
    const Properties&  props,
    const Properties&  globdat )

{
  using jive::implict::newSolverModule;

  Ref<SolverModule>  solver = newSolverModule (
                                joinNames ( name, SOLVER_PROP ), conf, props, globdat
                              );

  return newInstance<Self> ( name, solver );
}


//-----------------------------------------------------------------------
//   declare
//-----------------------------------------------------------------------

void AdaptiveSteppingModule::declare ()
{
  using jive::app::ModuleFactory;

  ModuleFactory::declare ( TYPE_NAME, & makeNew );
}


//-----------------------------------------------------------------------
//   setStepSize_
//-----------------------------------------------------------------------

void AdaptiveSteppingModule::setStepSize_ ( const Properties& globdat )
{
  using jive::implict::PropNames;

  if ( increment_ == sentIncr_ )
  {
    return;
  }

  // Step size of the models (e.g. the load step of DirichletModel)

  Properties  params;

  params.set ( XProps::STEP_SIZE,   increment_  );
  params.set ( XProps::STEP_SIZE_0, increment0_ );

  model_->takeAction ( XActions::SET_STEP_SIZE, params, globdat );

  // Time step of a transient solver

  Properties  props;

  props.set ( joinNames( solver_->getName(), PropNames::DELTA_TIME ),
              increment_ );

  solver_->configure ( props, globdat );

  sentIncr_ = increment_;
}


//-----------------------------------------------------------------------
//   commit_
//-----------------------------------------------------------------------

void AdaptiveSteppingModule::commit_ ( const Properties& globdat )
{
  // The solver has sent COMMIT and committed the step number

  Globdat::commitTime ( globdat );

  ++nCommTotal_;

  increment0_ = increment_;

  double  t;
  idx_t   step;

  globdat.get ( t,    Globdat::TIME      );
  globdat.get ( step, Globdat::TIME_STEP );

  // Scheduled reduction after the listed steps. For 'fixed' it scales
  // the fixed increment for the rest of the run.

  bool  reduceNow = false;

  for ( idx_t i = 0; i < reduceSteps_.size(); i++ )
  {
    if ( reduceSteps_[i] == step )
    {
      reduceNow = true;
      scale_   *= reduction_;
      break;
    }
  }

  // Next increment, by the type of adaptivity

  switch ( adaptivity_ )
  {
  case ADAPTIVE:

    // Every 4 iterations above (below) optIter halve (double) the step

    increment_ *= std::pow ( 0.5, (double) (maxNIter_ - optIter_) / 4.0 );
    break;

  case CRISFIELD:

    // (optIter / n)^exponent; a step without iterations counts as one

    increment_ *= std::pow ( (double) optIter_ /
                             (double) max ( maxNIter_, (idx_t) 1 ),
                             exponent_ );
    break;

  case REDUCE:

    break;

  case FIXED:

    // Back to startIncr (a cut after a failure lasts one step)

    increment_ = startIncr_ * scale_;
    break;

  default:

    break;
  }

  if ( reduceNow && adaptivity_ != FIXED )
  {
    increment_ *= reduction_;
  }

  clampIncrement_ ();

  print ( System::info( myName_ ), myName_, " : step ", step,
          " committed at t = ", t, " (increment ", increment0_,
          ", ", maxNIter_, " iterations); next increment ",
          increment_, "\n" );

  // Reset the counters of this step

  maxNIter_     = 0;
  nContinues_   = 0;
  maxIncrTried_ = 0.0;
  triedSmall_   = false;

  printStats_ ();
}


//-----------------------------------------------------------------------
//   continue_
//-----------------------------------------------------------------------

void AdaptiveSteppingModule::continue_

  ( const Properties&  params,
    const Properties&  globdat )

{
  // The solver is not cancelled: the converged (but not accepted)
  // solution is a good starting point. Time and step number go back
  // to the last committed step; the next advance moves them on again.

  System::out() << "Continuing with this load step\n\n";

  Globdat::restoreTime ( globdat );
  Globdat::restoreStep ( globdat );

  ++nContinues_;
  ++nContTotal_;

  params.set ( XProps::N_CONTINUES, nContinues_ );

  model_->takeAction ( XActions::CONTINUE, params, globdat );
}


//-----------------------------------------------------------------------
//   cancel_
//-----------------------------------------------------------------------

void AdaptiveSteppingModule::cancel_ ( const Properties& globdat )
{
  ++nCancTotal_;

  nCancCont_  += nContinues_;
  nContinues_  = 0;
  maxNIter_    = 0;

  // Restores the step number and sends CANCEL

  solver_->cancel ( globdat );

  Globdat::restoreTime ( globdat );
}


//-----------------------------------------------------------------------
//   reduceStep_
//-----------------------------------------------------------------------

bool AdaptiveSteppingModule::reduceStep_ ()
{
  if ( ! triedSmall_ && increment_ > minIncr_ )
  {
    increment_ = max ( increment_ * reduction_, minIncr_ );

    return true;
  }

  triedSmall_ = true;

  return false;
}


//-----------------------------------------------------------------------
//   increaseStep_
//-----------------------------------------------------------------------

bool AdaptiveSteppingModule::increaseStep_ ()
{
  if ( maxIncrTried_ >= maxIncr_ )
  {
    return false;
  }

  maxIncrTried_ = min ( maxIncrTried_ / reduction_, maxIncr_ );
  increment_    = maxIncrTried_;

  return true;
}


//-----------------------------------------------------------------------
//   clampIncrement_
//-----------------------------------------------------------------------

void AdaptiveSteppingModule::clampIncrement_ ()
{
  increment_ = min ( max( increment_, minIncr_ ), maxIncr_ );
}


//-----------------------------------------------------------------------
//   printStats_
//-----------------------------------------------------------------------

void AdaptiveSteppingModule::printStats_ ()
{
  if ( ! writeStats_ || ! statOut_ )
  {
    return;
  }

  *statOut_ <<         nRunTotal_  << ' '  << nCommTotal_
            << ' '  << nCancTotal_ << ' '  << nContTotal_
            << ' '  << nCancCont_  << ' '  << nIterTotal_
            << "  " << cpuTimer_.toDouble()
            << endl;

  statOut_->flush ();
}
