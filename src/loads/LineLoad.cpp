/** @file LineLoad.cpp
 *  @brief Constant loads on all DOF types of a group of boundary
 *         elements (Neumann boundary conditions).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *  Date: 13 March 2022
 *
 *  Updates (when, what and who)
 *     - [20 December 2026] Ported to eagle, see LineLoad.h. (RB)
 *     - [21 December 2026] Renamed from LineLoad (type name
 *       "Neumann") to LineLoad, after SurfaceLoad and BodyLoad. (RB)
 */

#include <jem/base/System.h>
#include <jem/base/IllegalInputException.h>
#include <jive/util/utilities.h>
#include <jive/geom/BShapeFactory.h>
#include <jive/model/Actions.h>
#include <jive/model/ModelFactory.h>

#include "loads/LineLoad.h"
#include "util/XNames.h"


//=======================================================================
//   class LineLoad
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------


const char*  LineLoad::TYPE_NAME          = "LineLoad";
const char*  LineLoad::LOADS_PROP         = "loads";
const char*  LineLoad::SHAPE_PROP         = "shape";
const char*  LineLoad::DTIME_PROP         = "dtime";
const char*  LineLoad::DTIME_MULT_PROP    = "dtimeMult";


//-----------------------------------------------------------------------
//   constructors & destructor
//-----------------------------------------------------------------------

LineLoad::LineLoad

  ( const String&      name,
    const Properties&  conf,
    const Properties&  props,
    const Properties&  globdat ) :

    Super ( name )

{
  using jive::util::joinNames;
  using jive::geom::BShapeFactory;

  Properties    myProps = props.findProps ( myName_ );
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
      String::format (
        "invalid node rank: %d (should be 1, 2 or 3)", rank_
      )
    );
  }

  shape_ = BShapeFactory::newInstance (
    joinNames ( myName_, SHAPE_PROP ),
    conf,
    props
  );

  if ( shape_->globalRank() != rank_ )
  {
    throw IllegalInputException (
      context,
      String::format (
        "shape has invalid rank: %d (should be %d)",
        shape_->globalRank (),
        rank_
      )
    );
  }

  elems_.checkSomeElements (
    context,
    egroup_.getIndices (),
    shape_->nodeCount  ()
  );

  // All DOF types of the DOF space get a load

  dofs_  = XDofSpace::get ( nodes_.getData(), globdat );

  const idx_t  ndofs = dofs_->typeCount ();

  dofTypes_.resize ( ndofs );

  for ( idx_t i = 0; i < ndofs; i++ )
  {
    dofTypes_[i] = i;
  }

  myProps.get ( loads_, LOADS_PROP );
  myConf. set ( LOADS_PROP, loads_ );

  if ( loads_.size() != ndofs )
  {
    throw IllegalInputException (
      context,
      String::format (
        "loads has invalid size: %d (should be %d, one per DOF type)",
        loads_.size(),
        ndofs
      )
    );
  }

  dtime_ = 1.0;
  myProps.find ( dtime_, DTIME_PROP );
  myConf. set  ( DTIME_PROP, dtime_ );

  dtimeMult_ = false;
  myProps.find ( dtimeMult_, DTIME_MULT_PROP );
  myConf. set  ( DTIME_MULT_PROP, dtimeMult_ );
}


LineLoad::~LineLoad ()
{}


//-----------------------------------------------------------------------
//   takeAction
//-----------------------------------------------------------------------


bool LineLoad::takeAction

  ( const String&      action,
    const Properties&  params,
    const Properties&  globdat )

{
  using jive::model::Actions;
  using jive::model::ActionParams;

  if ( action == Actions::GET_EXT_VECTOR )
  {
    Vector fext;
    double scale = 1.0;

    params.find ( scale, ActionParams::SCALE_FACTOR );
    params.get  ( fext,  ActionParams::EXT_VECTOR   );

    getExtForce_ ( fext, scale );

    return true;
  }

  // SET_STEP_SIZE: a solver changes the time step

  if ( action == XActions::SET_STEP_SIZE )
  {
    params.get ( dtime_, XProps::STEP_SIZE );

    return true;
  }

  return false;
}


//-----------------------------------------------------------------------
//   getExtForce_
//-----------------------------------------------------------------------

void LineLoad::getExtForce_

  ( const Vector&       fext,
    double              scale ) const

{
  IdxVector ielems    = egroup_.getIndices ();
  Matrix    sfuncs    = shape_->getShapeFunctions ();

  const int elemCount = ielems.size         ();
  const int nodeCount = shape_->nodeCount   ();
  const int ipCount   = shape_->ipointCount ();
  const int loadCount = dofTypes_.size      ();
  const int dofCount  = nodeCount * loadCount ;

  Vector    fe        ( dofCount          );
  IdxVector idofs     ( dofCount          );
  IdxVector inodes    ( nodeCount         );
  Vector    weights   ( ipCount           );
  Matrix    coords    ( rank_, nodeCount  );
  Matrix    normals   ( rank_, ipCount    );

  const double factor = dtimeMult_ ? scale * dtime_ : scale;

  for ( idx_t ie = 0; ie < elemCount; ie++ )
  {
    const idx_t ielem = ielems[ie];

    elems_. getElemNodes  ( inodes, ielem  );
    nodes_. getSomeCoords ( coords, inodes );
    dofs_-> getDofIndices ( idofs,  inodes, dofTypes_ );
    shape_->getNormals    ( normals, weights, coords );

    fe = 0.0;

    for ( int ip = 0; ip < ipCount; ip++ )
    {
      for ( int ldof = 0; ldof < loadCount; ldof++ )
      {
        const double load = factor * weights[ip] * loads_[ldof];

        fe[slice(ldof,END,loadCount)] += load * sfuncs(ALL,ip);
      }
    }

    select ( fext, idofs ) += fe;
  }
}


//-----------------------------------------------------------------------
//   makeNew
//-----------------------------------------------------------------------


Ref<Model> LineLoad::makeNew

  ( const String&       name,
    const Properties&   conf,
    const Properties&   props,
    const Properties&   globdat )

{
  return newInstance<Self> ( name, conf, props, globdat );
}


//-----------------------------------------------------------------------
//   declare
//-----------------------------------------------------------------------


void LineLoad::declare ()
{
  using jive::model::ModelFactory;

  ModelFactory::declare ( TYPE_NAME, & makeNew );
}
