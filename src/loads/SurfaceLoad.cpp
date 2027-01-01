/** @file SurfaceLoad.cpp
 *  @brief Implementation of SurfaceLoad (pressure normal to the
 *         element faces).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [07 December 2026] Created. (RB)
 *     - [19 December 2026] Parallel runs: a process may have no loaded
 *       faces. (RB)
 */

#include <algorithm>
#include <cmath>
#include <map>
#include <vector>

#include <jem/base/Exception.h>
#include <jem/base/array/operators.h>
#include <jem/base/array/select.h>
#include <jem/base/IllegalInputException.h>
#include <jem/base/System.h>
#include <jem/mp/Context.h>
#include <jem/mp/utilities.h>
#include <jive/mp/Globdat.h>
#include <jive/util/FuncUtils.h>
#include <jive/model/ModelFactory.h>
#include <jive/geom/BoundaryShape.h>
#include <jive/fem/NodeGroup.h>

#include "loads/SurfaceLoad.h"


using jem::idx_t;
using jem::newInstance;
using jem::Ref;
using jem::String;
using jem::System;
using jem::Exception;
using jem::IllegalInputException;
using jem::util::Properties;
using jive::Vector;
using jive::Matrix;
using jive::IdxVector;
using jive::BoolVector;
using jive::util::FuncUtils;
using jive::model::Model;
using jive::geom::BShape;
using jive::fem::NodeGroup;


//=======================================================================
//   class SurfaceLoad
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char*  SurfaceLoad::TYPE_NAME       = "SurfaceLoad";
const char*  SurfaceLoad::NODE_GROUP_PROP = "nodeGroup";
const char*  SurfaceLoad::PRESSURE_PROP   = "pressure";
const char*  SurfaceLoad::SHEAR_PROP      = "shear";
const char*  SurfaceLoad::SHEAR_DIR_PROP  = "shearDir";
const char*  SurfaceLoad::TRACTION_PROP   = "traction";


//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------

SurfaceLoad::SurfaceLoad

  ( const String&      name,
    const Properties&  conf,
    const Properties&  props,
    const Properties&  globdat ) :

    Super ( name, conf, props, globdat )

{
  Properties  myProps = props.getProps  ( myName_ );
  Properties  myConf  = conf .makeProps ( myName_ );

  myProps.get ( groupName_, NODE_GROUP_PROP );
  myConf .set ( NODE_GROUP_PROP, groupName_ );

  findFaces_ ( groupName_, globdat );
}


SurfaceLoad::~SurfaceLoad ()
{}


//-----------------------------------------------------------------------
//   configure_
//-----------------------------------------------------------------------

void SurfaceLoad::configure_

  ( const Properties&  myProps,
    const Properties&  globdat )

{
  const String  args = spaceArgs_ ();

  FuncUtils::configFunc  ( pressure_, args, PRESSURE_PROP,
                           myProps, globdat );
  FuncUtils::configFunc  ( shear_,    args, SHEAR_PROP,
                           myProps, globdat );

  traction_.resize ( 0 );

  FuncUtils::configFuncs ( traction_, args, TRACTION_PROP,
                           myProps, globdat );

  if ( traction_.size() > 0 && traction_.size() != rank_ )
  {
    myProps.propertyError (
      TRACTION_PROP,
      String::format ( "has %d entries; should have %d (one per "
                       "direction)", traction_.size(), rank_ )
    );
  }

  // Shear: along the face tangent (2D), or along the projection of
  // shearDir on the face (3D); not defined in 1D

  if ( shear_ != nullptr )
  {
    if ( rank_ == 1 )
    {
      myProps.propertyError (
        SHEAR_PROP,
        "no shear in 1D (a face is a point); use traction"
      );
    }

    if ( rank_ == 3 )
    {
      Vector  d;

      if ( ! findVector_( d, myProps, SHEAR_DIR_PROP ) )
      {
        myProps.propertyError (
          SHEAR_DIR_PROP,
          "missing: in 3D the shear needs a direction"
        );
      }

      if ( d.size() != 3 )
      {
        myProps.propertyError ( SHEAR_DIR_PROP, "should have 3 entries" );
      }

      const double  len = std::sqrt ( d[0]*d[0] + d[1]*d[1] + d[2]*d[2] );

      if ( len <= 0.0 )
      {
        myProps.propertyError ( SHEAR_DIR_PROP, "must not be zero" );
      }

      shearDir_.resize ( 3 );

      shearDir_ = d / len;
    }
  }

  if ( pressure_ == nullptr && shear_ == nullptr &&
       traction_.size() == 0 )
  {
    myProps.propertyError (
      PRESSURE_PROP,
      "no load: give pressure, shear, traction or a combination"
    );
  }
}


//-----------------------------------------------------------------------
//   getConfig_
//-----------------------------------------------------------------------

void SurfaceLoad::getConfig_

  ( const Properties&  myConf,
    const Properties&  globdat ) const

{
  if ( pressure_ != nullptr )
  {
    FuncUtils::getConfig ( myConf, pressure_, PRESSURE_PROP );
  }

  if ( shear_ != nullptr )
  {
    FuncUtils::getConfig ( myConf, shear_, SHEAR_PROP );

    if ( rank_ == 3 )
    {
      myConf.set ( SHEAR_DIR_PROP, shearDir_ );
    }
  }

  if ( traction_.size() > 0 )
  {
    FuncUtils::getConfig ( myConf, traction_, TRACTION_PROP );
  }
}


//-----------------------------------------------------------------------
//   hasLoad_ & resolve_
//-----------------------------------------------------------------------

bool SurfaceLoad::hasLoad_ () const
{
  return pressure_ != nullptr || shear_ != nullptr ||
         traction_.size() > 0;
}


void SurfaceLoad::resolve_ ( const Properties& globdat )
{
  if ( pressure_ != nullptr )
  {
    FuncUtils::resolve ( *pressure_, globdat );
  }

  if ( shear_ != nullptr )
  {
    FuncUtils::resolve ( *shear_, globdat );
  }

  if ( traction_.size() > 0 )
  {
    FuncUtils::resolve ( traction_, globdat );
  }
}


//-----------------------------------------------------------------------
//   getExtVector_
//-----------------------------------------------------------------------

void SurfaceLoad::getExtVector_

  ( const Vector&      fext,
    double             scale,
    const Properties&  globdat )

{
  const idx_t  nodeCount = shape_->nodeCount ();

  IdxVector    inodes    ( nodeCount );
  Matrix       coords    ( rank_, nodeCount );
  Vector       xc        ( rank_ );
  Vector       xf        ( rank_ );
  Vector       n         ( rank_ );
  Vector       tvec      ( rank_ );

  double       args[5];

  getTimeArgs_ ( args, globdat );

  for ( idx_t iface = 0; iface < faceElems_.size(); iface++ )
  {
    const idx_t  ib    = faceIds_[iface];

    BShape*      bsh   = shape_->getBoundaryShape ( ib );
    IdxVector    bloc  = shape_->getBoundaryNodes ( ib );

    const idx_t  bn    = bloc.size         ();
    const idx_t  ipn   = bsh->ipointCount  ();

    // The geometry of the boundary shape is given by the face nodes;
    // its shape functions are those of the element (nodeCount rows,
    // zero for the nodes not on the face)

    Matrix       bcrd  ( rank_, bn  );
    Matrix       normals ( rank_, ipn );
    Matrix       xip   ( rank_, ipn );
    Vector       w     ( ipn );
    Matrix       sfuncs = bsh->getShapeFunctions ();
    IdxVector    idofs ( nodeCount * rank_ );
    Vector       fe    ( nodeCount * rank_ );

    elems_.getElemNodes ( inodes, faceElems_[iface] );
    nodes_.getSomeCoords ( coords, inodes );

    for ( idx_t a = 0; a < bn; a++ )
    {
      for ( idx_t k = 0; k < rank_; k++ )
      {
        bcrd(k,a) = coords(k,bloc[a]);
      }
    }

    // Normals and weights, and the global integration points

    bsh->getNormals                 ( normals, w, bcrd );
    bsh->getGlobalIntegrationPoints ( xip, bcrd );

    // Orient the normals outward: away from the element centre

    double  dir = 0.0;

    for ( idx_t k = 0; k < rank_; k++ )
    {
      xc[k] = 0.0;
      xf[k] = 0.0;

      for ( idx_t a = 0; a < nodeCount; a++ )
      {
        xc[k] += coords(k,a) / (double) nodeCount;
      }

      for ( idx_t a = 0; a < bn; a++ )
      {
        xf[k] += bcrd(k,a) / (double) bn;
      }

      dir += normals(k,0) * ( xf[k] - xc[k] );
    }

    const double  osign = ( dir < 0.0 ) ? -1.0 : 1.0;  // outward

    if ( axisym_ )
    {
      axiWeights_ ( w, xip );
    }

    // f_a = int N_a t dA,  t = -p n + tau s + t_global

    fe = 0.0;

    for ( idx_t ip = 0; ip < ipn; ip++ )
    {
      for ( idx_t k = 0; k < rank_; k++ )
      {
        args[k + 2] = xip(k,ip);
        n[k]        = osign * normals(k,ip);
      }

      tvec = 0.0;

      if ( pressure_ != nullptr )
      {
        const double  p = pressure_->getValue ( args );

        for ( idx_t k = 0; k < rank_; k++ )
        {
          tvec[k] -= p * n[k];
        }
      }

      if ( shear_ != nullptr )
      {
        const double  tau = shear_->getValue ( args );

        addShear_ ( tvec, tau, n );
      }

      for ( idx_t k = 0; k < traction_.size(); k++ )
      {
        tvec[k] += traction_[k]->getValue ( args );
      }

      const double  s = scale * w[ip];

      for ( idx_t a = 0; a < nodeCount; a++ )
      {
        for ( idx_t k = 0; k < rank_; k++ )
        {
          fe[a * rank_ + k] += s * sfuncs(a,ip) * tvec[k];
        }
      }
    }

    dofs_->getDofIndices ( idofs, inodes, dofTypes_ );

    fext[idofs] += fe;
  }
}


//-----------------------------------------------------------------------
//   addShear_
//-----------------------------------------------------------------------

void SurfaceLoad::addShear_

  ( const Vector&  t,
    double         tau,
    const Vector&  n ) const

{
  if ( rank_ == 2 )
  {
    // Tangent s = (-n_y, n_x): counterclockwise around the body

    t[0] -= tau * n[1];
    t[1] += tau * n[0];

    return;
  }

  // 3D: s is shearDir projected on the face plane, normalised

  const double  dn = shearDir_[0] * n[0] + shearDir_[1] * n[1] +
                     shearDir_[2] * n[2];

  double  s[3];
  double  len2 = 0.0;

  for ( idx_t k = 0; k < 3; k++ )
  {
    s[k]  = shearDir_[k] - dn * n[k];
    len2 += s[k] * s[k];
  }

  if ( len2 < 1.0e-12 )
  {
    throw Exception (
      getContext (),
      "shearDir is normal to a loaded face; the shear direction on "
      "that face is undefined"
    );
  }

  const double  f = tau / std::sqrt ( len2 );

  for ( idx_t k = 0; k < 3; k++ )
  {
    t[k] += f * s[k];
  }
}


//-----------------------------------------------------------------------
//   findFaces_
//-----------------------------------------------------------------------

void SurfaceLoad::findFaces_

  ( const String&      groupName,
    const Properties&  globdat )

{
  // Plain integers: idx_t is a class and does not work with std::sort

  typedef std::vector<long>       Key;
  typedef std::map<Key, int>      KeyCount;

  const String  context   = getContext ();
  NodeGroup     ngroup    = NodeGroup::get ( groupName, nodes_,
                            globdat, context );
  IdxVector     ielems    = egroup_.getIndices ();
  IdxVector     gnodes    = ngroup .getIndices ();

  const idx_t   nodeCount = shape_->nodeCount     ();
  const idx_t   bndCount  = shape_->boundaryCount ();

  BoolVector    inGroup   ( nodes_.size() );
  IdxVector     inodes    ( nodeCount );

  std::vector<long>   candElems;
  std::vector<long>   candIds;
  std::vector<Key>    candKeys;
  KeyCount            count;

  inGroup = false;

  for ( idx_t i = 0; i < gnodes.size(); i++ )
  {
    inGroup[gnodes[i]] = true;
  }

  // Faces with all nodes in the group; count each face (as a sorted
  // node list) over all elements of the group

  for ( idx_t ie = 0; ie < ielems.size(); ie++ )
  {
    elems_.getElemNodes ( inodes, ielems[ie] );

    for ( idx_t ib = 0; ib < bndCount; ib++ )
    {
      IdxVector  bloc = shape_->getBoundaryNodes ( ib );
      Key        key  ( (std::size_t) bloc.size() );
      bool       all  = true;

      for ( idx_t a = 0; a < bloc.size(); a++ )
      {
        key[a] = (long) inodes[bloc[a]];
        all    = all && inGroup[inodes[bloc[a]]];
      }

      std::sort ( key.begin(), key.end() );

      count[key]++;

      if ( all )
      {
        candElems.push_back ( (long) ielems[ie] );
        candIds  .push_back ( (long) ib );
        candKeys .push_back ( key );
      }
    }
  }

  // Keep the faces on the boundary of the group (counted once)

  idx_t  n        = 0;
  idx_t  internal = 0;

  faceElems_.resize ( (idx_t) candElems.size() );
  faceIds_  .resize ( (idx_t) candElems.size() );

  for ( std::size_t i = 0; i < candElems.size(); i++ )
  {
    if ( count[candKeys[i]] == 1 )
    {
      faceElems_[n] = (idx_t) candElems[i];
      faceIds_  [n] = (idx_t) candIds  [i];
      n++;
    }
    else
    {
      internal++;
    }
  }

  faceElems_.reshape ( n );
  faceIds_  .reshape ( n );

  // In a parallel run, only some of the processes may have loaded faces

  Ref<jem::mp::Context>  mpx = jive::mp::Globdat::getMPContext ( globdat );

  if ( jem::mp::allsum( *mpx, n ) == 0 )
  {
    throw IllegalInputException (
      context,
      "no element face on the boundary of the element group has all "
      "its nodes in node group `" + groupName + "'"
    );
  }

  System::info ( myName_ ) << myName_ << " : " << n
                           << " element faces loaded (node group `" << groupName << "')";

  if ( internal > 0 )
  {
    System::info ( myName_ ) << "; " << internal
                             << " internal faces skipped";
  }

  System::info ( myName_ ) << "\n";
}


//-----------------------------------------------------------------------
//   makeNew & declare
//-----------------------------------------------------------------------

Ref<Model> SurfaceLoad::makeNew

  ( const String&      name,
    const Properties&  conf,
    const Properties&  props,
    const Properties&  globdat )

{
  return newInstance<Self> ( name, conf, props, globdat );
}


void SurfaceLoad::declare ()
{
  using jive::model::ModelFactory;

  ModelFactory::declare ( TYPE_NAME, & makeNew );
}
