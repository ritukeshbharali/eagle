/*
 *  Copyright (C) 2009 TU Delft. All rights reserved.
 *
 *  Based on DispArclenModel. The original description of that class:
 *
 *  This class implements a model that combines displacement and
 *  arclen control. This model is designed for use in combination
 *  with FlexArclenModule to have a flexible path following solver.
 *  Boundary conditions are applied via a DispArclenBCs object that
 *  is member of this class.
 *
 *  There are two different solution strategies, each with it's own
 *  solver (NonlinModule or ArclenModule) and way of handling
 *  boundary conditions. The FlexArclenModule decides which strategy
 *  is applied and communicates with this model via takeAction calls.
 *
 *  The tasks of this model are:
 *   - let the DispArclenBCs apply correct boundary conditions
 *     (adaptive in step type and step size)
 *   - perform actions required for ArclenModule related to energy
 *     arclength method (compute dissipation etc)
 *   - pass information to FlexArclenModule for strategy decision
 *     making
 *
 *  Authors:
 *  V.P. Nguyen, V.P.Nguyen@tudelft.nl
 *  F.P. van der Meer, F.P.vanderMeer@tudelft.nl
 *
 *  Date: 27 February 2009
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file ConstLoadArclenModel.cpp
 *  @brief Constant load arc-length model, for use with the time step
 *         computing TSArclenModule.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 11 January 2024
 *
 *  Based on DispArclenModel by V.P. Nguyen and F.P. van der Meer
 *  (TU Delft, 2009).
 *
 *  Updates (when, what and who)
 *     - [20 December 2026] Ported to eagle, see ConstLoadArclenModel.h.
 *       (RB)
 */


#include <cmath>

#include <jem/base/array/operators.h>
#include <jem/base/System.h>
#include <jem/base/Float.h>
#include <jem/base/IllegalInputException.h>
#include <jem/util/Event.h>
#include <jem/util/Properties.h>
#include <jive/util/error.h>
#include <jive/util/DofSpace.h>
#include <jive/util/Globdat.h>
#include <jive/model/Actions.h>
#include <jive/model/ModelFactory.h>
#include <jive/implict/ArclenActions.h>
#include <jive/implict/SolverInfo.h>

#include "constraints/ConstLoadArclenModel.h"
#include "constraints/FalconConstraintModels.h"
#include "util/XNames.h"


using jem::io::endl;
using jive::model::Actions;
using jive::implict::ArclenActions;
using jive::implict::ArclenParams;
using jive::implict::SolverInfo;


//=======================================================================
//   class ConstLoadArclenModel
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------


const char*  ConstLoadArclenModel::TYPE_NAME       = "ConstLoadArclen";

const char*  ConstLoadArclenModel::OPT_ITER_PROP   = "optIter";
const char*  ConstLoadArclenModel::SWT_ITER_PROP   = "swtIter";
const char*  ConstLoadArclenModel::SWT_ENER_PROP   = "swtEnergy";
const char*  ConstLoadArclenModel::MIN_INCR_PROP   = "minIncr";
const char*  ConstLoadArclenModel::MAX_INCR_PROP   = "maxIncr";
const char*  ConstLoadArclenModel::REDUCTION_PROP  = "reduction";


//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------


ConstLoadArclenModel::ConstLoadArclenModel

  ( const String&      name,
    const Ref<Model>&  child ) :

    Super        ( name  ),
    updated_     ( 0  ),
    optIter_     ( 4  ),
    swtIter_     ( 10 ),
    maxNIter_    ( 4  ),
    out_         ( System::info( name ) )

{
  minIncr_       = 1.0e-3;
  maxIncr_       = 1.0e+1;
  arcLength_     = 0.0;
  arcLength0_    = 0.0;
  maxTried_      = 0.0;
  lastArclength_ = 0.0;
  reduction_     = .55;
  swtEner_       = Float::MAX_VALUE;

  dtime_         = 1.0;
  dtime0_        = 1.0;

  isLoadControl_ = true;
  isTmpLoad_     = false;
  hasDespaired_  = false;
  tempStep_      = false;
}


ConstLoadArclenModel::~ConstLoadArclenModel ()
{}


//-----------------------------------------------------------------------
//   takeAction
//-----------------------------------------------------------------------


bool ConstLoadArclenModel::takeAction

  ( const String&      action,
    const Properties&  params,
    const Properties&  globdat )

{
  // initialization

  if ( action == Actions::INIT )
  {
    init_ ( globdat );

    return true;
  }

  // compute arclength function

  if ( action == ArclenActions::GET_ARC_FUNC )
  {
    evalArcFunc_ ( params, globdat );

    return true;
  }

  if ( action == ArclenActions::GET_UNIT_LOAD )
  {
    getUnitLoad_ ( params, globdat );

    return true;
  }

  // perform checks on converged solution

  if ( action == XActions::CHECK_COMMIT )
  {
    checkSwitch_ ( params, globdat );

    return true;
  }

  // proceed to next time step

  if ( action == Actions::COMMIT )
  {
    commit_ ( params, globdat );

    return true;
  }

  // reset variables

  if ( action == Actions::CANCEL )
  {
    cancel_ ( params, globdat );

    return true;
  }

  // set step size (time step)

  if ( action == XActions::SET_STEP_SIZE )
  {
    setStepSize_ ( params, globdat );

    return true;
  }

  // adapt step size

  if ( action == XActions::ADAPT_STEP )
  {
    String how;

    params.get ( how, XProps::ADAPT_HOW );

    if      ( how == "reduce" )
    {
      reduceStep_ ( params, globdat );
    }
    else if ( how == "increase" )
    {
      increaseStep_ ( params, globdat  );
    }

    return true;
  }

  // switch to arclength control

  if ( action == XActions::TO_ARCLEN )
  {
    toArclControl_ ( params, globdat );

    return true;
  }

  // switch to load control

  if ( action == XActions::TO_DISP )
  {
    toLoadControl_ ( params, globdat );

    return true;
  }

  // STOP_ARCLEN: return DONE to make known that this is a model that
  // allows for strategy switching. The switch is issued by
  // FlexArclenModule.

  if ( action == XActions::STOP_ARCLEN )
  {
    params.set ( XActions::DONE, true );

    return true;
  }

  if ( action == "DESPAIR" )
  {
    hasDespaired_ = true;

    return true;
  }

  return false;
}


//-----------------------------------------------------------------------
//   findModel
//-----------------------------------------------------------------------


Model* ConstLoadArclenModel::findModel ( const String& name ) const
{
  return const_cast<Self*> ( this );
}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------


void ConstLoadArclenModel::configure

  ( const Properties&  props,
    const Properties&  globdat )

{
  Properties  myProps = props.findProps ( myName_ );

  double maxD = Float::MAX_VALUE;

  myProps.find ( optIter_,   OPT_ITER_PROP,  1,        1000 );
  myProps.find ( swtIter_,   SWT_ITER_PROP,  1,        1000 );
  myProps.find ( swtEner_,   SWT_ENER_PROP,  0.0,      maxD );
  myProps.find ( minIncr_,   MIN_INCR_PROP,  0.0,      maxD );
  myProps.find ( maxIncr_,   MAX_INCR_PROP,  minIncr_, maxD );
  myProps.find ( reduction_, REDUCTION_PROP, 0.0,      1.0  );
}


//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------


void ConstLoadArclenModel::getConfig

  ( const Properties&  conf,
    const Properties&  globdat ) const

{
  Properties  myConf = conf.makeProps ( myName_ );

  myConf.set ( OPT_ITER_PROP,    optIter_      );
  myConf.set ( SWT_ITER_PROP,    swtIter_      );
  myConf.set ( SWT_ENER_PROP,    swtEner_      );
  myConf.set ( MIN_INCR_PROP,    minIncr_      );
  myConf.set ( MAX_INCR_PROP,    maxIncr_      );
  myConf.set ( REDUCTION_PROP,   reduction_    );
}


//-----------------------------------------------------------------------
//   setMaxIter
//-----------------------------------------------------------------------


void ConstLoadArclenModel::setMaxIter ( idx_t count )
{
  JEM_PRECHECK ( count > 0 );

  optIter_ = count;
}


//-----------------------------------------------------------------------
//   setIncrRange
//-----------------------------------------------------------------------


void ConstLoadArclenModel::setIncrRange

  ( double  minIncr,
    double  maxIncr )

{
  JEM_PRECHECK ( minIncr >= 0.0 && minIncr < maxIncr );

  minIncr_ = minIncr;
  maxIncr_ = maxIncr;
}


//-----------------------------------------------------------------------
//   makeNew
//-----------------------------------------------------------------------


Ref<Model> ConstLoadArclenModel::makeNew

  ( const String&      name,
    const Properties&  conf,
    const Properties&  props,
    const Properties&  globdat )

{
  return newInstance<Self> ( name );
}


//-----------------------------------------------------------------------
//   init_
//-----------------------------------------------------------------------


void ConstLoadArclenModel::init_ ( const Properties& globdat )
{
  using jem::util::connect;

  dofs_    = DofSpace::get ( globdat, getContext() );
  updated_ = 0;

  connect ( dofs_->newSizeEvent,   this, & Self::dofsChanged_ );
  connect ( dofs_->newOrderEvent,  this, & Self::dofsChanged_ );

  dofs_->resetEvents ();
}


//-----------------------------------------------------------------------
//   evalArcFunc_
//-----------------------------------------------------------------------


void ConstLoadArclenModel::evalArcFunc_

  ( const Properties&  params,
    const Properties&  globdat )

{
  // The arc-length function is the dissipation computed by the FE
  // model minus the arc-length value.

  double  dEnergy;

  if ( ! globdat.find ( dEnergy, XProps::FE_DISSIPATION ) )
  {
    throw IllegalInputException (
      getContext (),
      "the finite element model must set XProps::FE_DISSIPATION "
      "(arcLenMode = true)"
    );
  }

  maxTried_ = jem::max ( maxTried_, arcLength_ );

  params.set ( ArclenParams::ARC_FUNC, dEnergy - arcLength_ );
}


//-----------------------------------------------------------------------
//   getUnitLoad_
//-----------------------------------------------------------------------


void ConstLoadArclenModel::getUnitLoad_

  ( const Properties&  params,
    const Properties&  globdat )

{
  // The unit load is taken from the FE model.

  using jive::util::sizeError;

  Vector f, unitLoad;

  if ( ! globdat.find ( f, XProps::FE_UNIT_LOAD ) )
  {
    throw IllegalInputException (
      getContext (),
      "the finite element model must set XProps::FE_UNIT_LOAD "
      "(arcLenMode = true)"
    );
  }

  params.get ( unitLoad, ArclenParams::UNIT_LOAD );

  if ( f.size() != unitLoad.size() )
  {
    sizeError ( getContext(),
                "unit load vector", f.size(), unitLoad.size() );
  }

  // The pressure equation is not multiplied by dtime: the unit load is
  // minus the time derivative of the residual (hydraulic fracture).

  unitLoad = -f;
}


//-----------------------------------------------------------------------
//   commit_
//-----------------------------------------------------------------------


void ConstLoadArclenModel::commit_

  ( const Properties&  params,
    const Properties&  globdat )

{
  // Under load control: continue with the same step size and the
  // constant external load.

  // Under arc-length control: adapt the arc-length value to the
  // number of iterations.

  if ( ! isLoadControl_ )
  {
    arcLength0_ = arcLength_;
    dtime0_     = dtime_;

    if ( maxNIter_ < optIter_ )
    {
      arcLength_ *=  1.15;
    }
    else
    {
      double n    = ( maxNIter_ - optIter_ ) / 4.0;
      arcLength_ *= std::pow ( 0.5, n );
    }

    // bound the arc-length value

    if        ( arcLength_ < minIncr_ )
    {
      arcLength_ = minIncr_;
    }
    else if   ( arcLength_ > maxIncr_ )
    {
      arcLength_ = maxIncr_;
    }

    out_ << "arcLength = " << arcLength_ << endl;
  }

  maxNIter_     = 0;
  maxTried_     = 0.0;
  hasDespaired_ = false;
  tempStep_     = false;
}

//-----------------------------------------------------------------------
//   cancel_
//-----------------------------------------------------------------------

void ConstLoadArclenModel::cancel_

  ( const Properties&  params,
    const Properties&  globdat )

{
  maxNIter_     = 0;
  hasDespaired_ = false;
  dtime_        = dtime0_;
}

//-----------------------------------------------------------------------
//   checkSwitch_
//-----------------------------------------------------------------------

void ConstLoadArclenModel::checkSwitch_

  ( const Properties&  params,
    const Properties&  globdat )

{
  using jive::util::Globdat;

  // store number of iterations for adaptive stepping

  idx_t  iiter = 0;
  idx_t  step  = 0;

  params .get  ( iiter, SolverInfo::ITER_COUNT );
  globdat.find ( step,  Globdat::TIME_STEP );

  maxNIter_ = jem::max ( maxNIter_, iiter );

  if ( isLoadControl_ && ! tempStep_ && step > 1 )
  {
    // The dissipated energy of this step; set by the FE model
    // whenever it assembles the internal force.

    if ( ! globdat.find ( lastArclength_, XProps::FE_DISSIPATION ) )
    {
      throw IllegalInputException (
        getContext (),
        "the finite element model must set XProps::FE_DISSIPATION "
        "(arcLenMode = true)"
      );
    }

    if ( lastArclength_ > swtEner_ ||
        ( iiter > swtIter_ && lastArclength_ > minIncr_ ) )
    {
      params.set ( XActions::DO_SWITCH, "please" );

      arcLength_ = lastArclength_;
    }
  }
}

//-----------------------------------------------------------------------
//   setStepSize_
//-----------------------------------------------------------------------

void ConstLoadArclenModel::setStepSize_

  ( const Properties&  params,
    const Properties&  globdat )

{
  double dt;

  params.get ( dt, XProps::STEP_SIZE );

  dtime_ = dt;
}

//-----------------------------------------------------------------------
//   reduceStep_
//-----------------------------------------------------------------------

void ConstLoadArclenModel::reduceStep_

  ( const Properties&  params,
    const Properties&  globdat )

{
  // Reduce the path parameter, not below minIncr. Without DONE, the
  // solver goes on to the next strategy.

  if ( ! isLoadControl_ && arcLength_ > minIncr_ )
  {
    arcLength_ = jem::max ( arcLength_ * reduction_, minIncr_ );

    out_ << "Path following parameter reduced to "
         << arcLength_ << "\n";

    params.set ( XActions::DONE, true );
  }
}

//-----------------------------------------------------------------------
//   increaseStep_
//-----------------------------------------------------------------------

void ConstLoadArclenModel::increaseStep_

  ( const Properties&  params,
    const Properties&  globdat )

{
  // Increase the largest value that has been tried in this step (the
  // smaller ones have failed), not above maxIncr

  const double  tried = jem::max ( maxTried_, arcLength_ );

  if ( ! isLoadControl_ && tried > 0.0 && tried < maxIncr_ )
  {
    arcLength_ = jem::min ( tried / reduction_, maxIncr_ );

    out_ << "Path following parameter increased to "
         << arcLength_ << "\n";

    params.set ( XActions::DONE, true );
  }
}

//-----------------------------------------------------------------------
//   toArclControl_
//-----------------------------------------------------------------------

void ConstLoadArclenModel::toArclControl_

  ( const Properties&  params,
    const Properties&  globdat )

{
  bool  accepted = true;

  globdat.find ( accepted, XProps::ACCEPTED );

  // After a failed step there may be no energy to start from (zero if the
  // first step fails). After an accepted step, commit_ applies the bounds.

  if ( ! accepted )
  {
    arcLength_ = jem::min ( jem::max ( arcLength_, minIncr_ ), maxIncr_ );
  }

  isTmpLoad_ = isLoadControl_ = false;

  out_ << "Switching to arclength control with dEnergy: "
       << arcLength_ << endl;
}

//-----------------------------------------------------------------------
//   toLoadControl_
//-----------------------------------------------------------------------

void ConstLoadArclenModel::toLoadControl_

  ( const Properties&  params,
    const Properties&  globdat )

{
  isLoadControl_ = true;

  out_ << "Switching back to load control " << "\n";
}


//-----------------------------------------------------------------------
//   dofsChanged_
//-----------------------------------------------------------------------


void ConstLoadArclenModel::dofsChanged_ ()
{
  updated_ = 0;
}


//=======================================================================
//   related functions
//=======================================================================

//-----------------------------------------------------------------------
//   declareConstLoadArclenModel
//-----------------------------------------------------------------------


void declareConstLoadArclenModel ()
{
  using jive::model::ModelFactory;

  ModelFactory::declare ( ConstLoadArclenModel::TYPE_NAME,
                          & ConstLoadArclenModel::makeNew );
}
