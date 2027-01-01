/** @file ElementLoad.cpp
 *  @brief Implementation of ElementLoad, the base class of the load
 *         models.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [07 December 2026] Created. (RB)
 */

#include <jem/base/Exception.h>
#include <jem/base/IllegalInputException.h>
#include <jem/util/PropertyException.h>
#include <jive/util/utilities.h>
#include <jive/model/Actions.h>
#include <jive/model/Globdat.h>
#include <jive/geom/IShapeFactory.h>

#include "loads/ElementLoad.h"
#include "util/Constants.h"


using jem::idx_t;
using jem::String;
using jem::Exception;
using jem::IllegalInputException;
using jem::util::Properties;
using jive::Vector;
using jive::Matrix;
using jive::util::XDofSpace;
using jive::fem::ElementGroup;


//=======================================================================
//   class ElementLoad
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char*  ElementLoad::SHAPE_PROP   = "shape";
const char*  ElementLoad::AXISYM_PROP  = "axisymmetric";
const char*  ElementLoad::DOF_NAMES[3] = { "ux", "uy", "uz" };


//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------

ElementLoad::ElementLoad

  ( const String&      name,
    const Properties&  conf,
    const Properties&  props,
    const Properties&  globdat ) :

    Super   ( name  ),
    rank_   ( 0     ),
    axisym_ ( false )

{
  using jive::util::joinNames;
  using jive::geom::IShapeFactory;

  Properties    myProps = props.getProps  ( myName_ );
  Properties    myConf  = conf .makeProps ( myName_ );

  const String  context = getContext ();

  egroup_ = ElementGroup::get ( myConf, myProps, globdat, context );
  elems_  = egroup_.getElements ();
  nodes_  = elems_ .getNodes    ();
  rank_   = nodes_ .rank        ();

  if ( rank_ < 1 || rank_ > 3 )
  {
    throw IllegalInputException (
      context,
      String::format ( "invalid node rank: %d (should be 1, 2 or 3)",
                       rank_ )
    );
  }

  // The shape of the elements (as in the bulk model)

  shape_ = IShapeFactory::newInstance (
             joinNames ( myName_, SHAPE_PROP ),
             conf,
             props
           );

  if ( shape_->globalRank() != rank_ )
  {
    throw IllegalInputException (
      context,
      String::format ( "shape has invalid rank: %d (should be %d)",
                       shape_->globalRank(), rank_ )
    );
  }

  elems_.checkSomeElements ( context,
                             egroup_.getIndices (),
                             shape_->nodeCount  () );

  // The displacement DOFs (added by the bulk model as well)

  dofs_ = XDofSpace::get ( nodes_.getData(), globdat );

  dofTypes_.resize ( rank_ );

  for ( idx_t i = 0; i < rank_; i++ )
  {
    dofTypes_[i] = dofs_->addType ( DOF_NAMES[i] );
  }

  dofs_->addDofs ( elems_.getUniqueNodesOf( egroup_.getIndices() ),
                   dofTypes_ );
}


ElementLoad::~ElementLoad ()
{}


//-----------------------------------------------------------------------
//   configure
//-----------------------------------------------------------------------

void ElementLoad::configure

  ( const Properties&  props,
    const Properties&  globdat )

{
  Properties  myProps = props.findProps ( myName_ );

  myProps.find ( axisym_, AXISYM_PROP );

  if ( axisym_ && rank_ != 2 )
  {
    myProps.propertyError ( AXISYM_PROP,
                            "axisymmetric loads need a 2D mesh" );
  }

  configure_ ( myProps, globdat );
}


//-----------------------------------------------------------------------
//   getConfig
//-----------------------------------------------------------------------

void ElementLoad::getConfig

  ( const Properties&  conf,
    const Properties&  globdat ) const

{
  Properties  myConf = conf.makeProps ( myName_ );

  myConf.set ( AXISYM_PROP, axisym_ );

  getConfig_ ( myConf, globdat );
}


//-----------------------------------------------------------------------
//   takeAction
//-----------------------------------------------------------------------

bool ElementLoad::takeAction

  ( const String&      action,
    const Properties&  params,
    const Properties&  globdat )

{
  using jive::model::Actions;
  using jive::model::ActionParams;

  if ( action == Actions::GET_EXT_VECTOR && hasLoad_() )
  {
    Vector  fext;
    double  scale = 1.0;

    params.find ( scale, ActionParams::SCALE_FACTOR );
    params.get  ( fext,  ActionParams::EXT_VECTOR   );

    try
    {
      resolve_      ( globdat );
      getExtVector_ ( fext, scale, globdat );
    }
    catch ( Exception& ex )
    {
      ex.setContext ( getContext() );
      throw;
    }

    return true;
  }

  return false;
}


//-----------------------------------------------------------------------
//   spaceArgs_
//-----------------------------------------------------------------------

String ElementLoad::spaceArgs_ () const
{
  if      ( rank_ == 1 )
  {
    return "i, t, x";
  }
  else if ( rank_ == 2 )
  {
    return "i, t, x, y";
  }
  else
  {
    return "i, t, x, y, z";
  }
}


//-----------------------------------------------------------------------
//   getTimeArgs_
//-----------------------------------------------------------------------

void ElementLoad::getTimeArgs_

  ( double*            args,
    const Properties&  globdat ) const

{
  using jive::model::Globdat;

  idx_t   step = 0;
  double  t    = 0.0;

  globdat.find ( step, Globdat::TIME_STEP );
  globdat.find ( t,    Globdat::TIME      );

  args[0] = (double) step;
  args[1] = t;
}


//-----------------------------------------------------------------------
//   axiWeights_
//-----------------------------------------------------------------------

void ElementLoad::axiWeights_

  ( const Vector&  w,
    const Matrix&  x ) const

{
  for ( idx_t ip = 0; ip < w.size(); ip++ )
  {
    const double  r = x(1,ip);

    if ( r <= 0.0 )
    {
      throw Exception (
        JEM_FUNC,
        String::format (
          "axisymmetric load: integration point at radius %g; "
          "the mesh must lie in y > 0 (y is the radius)", r
        )
      );
    }

    w[ip] *= 2.0 * PI * r;
  }
}


//-----------------------------------------------------------------------
//   findVector_
//-----------------------------------------------------------------------

bool ElementLoad::findVector_

  ( Vector&            v,
    const Properties&  props,
    const char*        name )

{
  try
  {
    return props.find ( v, name );
  }
  catch ( const jem::util::PropertyException& )
  {
    jive::IdxVector  iv;

    props.get ( iv, name );

    v.resize ( iv.size() );

    for ( idx_t i = 0; i < iv.size(); i++ )
    {
      v[i] = (double) iv[i];
    }

    return true;
  }
}
