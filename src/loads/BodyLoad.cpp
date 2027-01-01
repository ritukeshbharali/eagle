/** @file BodyLoad.cpp
 *  @brief Implementation of BodyLoad (gravity and centrifugal body
 *         forces).
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [07 December 2026] Created. (RB)
 */

#include <cmath>

#include <jem/base/array/operators.h>
#include <jem/base/array/select.h>
#include <jive/model/ModelFactory.h>

#include "loads/BodyLoad.h"
#include "materials/research/Material.h"


using jem::idx_t;
using jem::newInstance;
using jem::Ref;
using jem::String;
using jem::util::Properties;
using jive::Vector;
using jive::Matrix;
using jive::IdxVector;
using jive::util::FuncUtils;
using jive::model::Model;


//=======================================================================
//   class BodyLoad
//=======================================================================

//-----------------------------------------------------------------------
//   static data
//-----------------------------------------------------------------------

const char*  BodyLoad::TYPE_NAME     = "BodyLoad";
const char*  BodyLoad::MATERIAL_PROP = "material";
const char*  BodyLoad::GRAVITY_PROP  = "gravity";
const char*  BodyLoad::OMEGA_PROP    = "omega";
const char*  BodyLoad::CENTER_PROP   = "center";
const char*  BodyLoad::AXIS_PROP     = "axis";


//-----------------------------------------------------------------------
//   constructor & destructor
//-----------------------------------------------------------------------

BodyLoad::BodyLoad

  ( const String&      name,
    const Properties&  conf,
    const Properties&  props,
    const Properties&  globdat ) :

    Super ( name, conf, props, globdat )

{
  // The material of the bulk model, for its density (`rho`)

  Properties  myProps = props.getProps  ( myName_ );
  Properties  myConf  = conf .makeProps ( myName_ );

  material_ = newMaterial ( rank_, MATERIAL_PROP, myConf, myProps,
                            globdat );

  center_.resize ( rank_ );
  axis_  .resize ( 3 );

  center_ = 0.0;
  axis_   = 0.0;
  axis_[2] = 1.0;
}


BodyLoad::~BodyLoad ()
{}


//-----------------------------------------------------------------------
//   configure_
//-----------------------------------------------------------------------

void BodyLoad::configure_

  ( const Properties&  myProps,
    const Properties&  globdat )

{
  // Material: the density and, in 2D, the axisymmetric state

  material_->configure ( myProps.getProps( MATERIAL_PROP ), globdat );

  if ( material_->getDensity() <= 0.0 )
  {
    myProps.propertyError (
      MATERIAL_PROP,
      "the material has no mass density: set `rho' in the "
      "material block"
    );
  }

  const bool  matAxisym = ( rank_ == 2 &&
                            material_->getState() ==
                            Material::AxiSymmetric );

  if ( axisym_ && ! matAxisym )
  {
    myProps.propertyError (
      AXISYM_PROP,
      "axisymmetric = true, but the material state is not "
      "AXISYMMETRIC"
    );
  }

  axisym_ = matAxisym;

  FuncUtils::configFunc  ( omega_, "i, t", OMEGA_PROP,
                           myProps, globdat );

  // Gravity: a constant acceleration vector

  gravity_.resize ( 0 );

  if ( findVector_( gravity_, myProps, GRAVITY_PROP ) )
  {
    if ( gravity_.size() != rank_ )
    {
      myProps.propertyError (
        GRAVITY_PROP,
        String::format ( "has %d entries; should have %d (one per "
                         "direction)", gravity_.size(), rank_ )
      );
    }

    if ( axisym_ && gravity_[1] != 0.0 )
    {
      myProps.propertyError (
        GRAVITY_PROP,
        "axisymmetric: gravity must be along the axis (the y "
        "component, the radial one, must be zero)"
      );
    }
  }

  if ( gravity_.size() == 0 && omega_ == nullptr )
  {
    myProps.propertyError (
      GRAVITY_PROP,
      "no load: give gravity, omega or both"
    );
  }

  // Rotation axis

  Vector  v;

  if ( findVector_( v, myProps, CENTER_PROP ) )
  {
    if ( v.size() != rank_ )
    {
      myProps.propertyError (
        CENTER_PROP,
        String::format ( "should have %d entries", rank_ )
      );
    }

    center_ = v;
  }

  if ( findVector_( v, myProps, AXIS_PROP ) )
  {
    if ( v.size() != 3 )
    {
      myProps.propertyError ( AXIS_PROP, "should have 3 entries" );
    }

    const double  len = std::sqrt ( v[0]*v[0] + v[1]*v[1] + v[2]*v[2] );

    if ( len <= 0.0 )
    {
      myProps.propertyError ( AXIS_PROP, "must not be zero" );
    }

    axis_ = v / len;
  }
}


//-----------------------------------------------------------------------
//   getConfig_
//-----------------------------------------------------------------------

void BodyLoad::getConfig_

  ( const Properties&  myConf,
    const Properties&  globdat ) const

{
  material_->getConfig ( myConf.makeProps( MATERIAL_PROP ), globdat );

  if ( gravity_.size() > 0 )
  {
    myConf.set ( GRAVITY_PROP, gravity_ );
  }

  FuncUtils::getConfig ( myConf, omega_,   OMEGA_PROP   );

  myConf.set ( CENTER_PROP, center_ );

  if ( rank_ == 3 )
  {
    myConf.set ( AXIS_PROP, axis_ );
  }
}


//-----------------------------------------------------------------------
//   hasLoad_ & resolve_
//-----------------------------------------------------------------------

bool BodyLoad::hasLoad_ () const
{
  return material_->getDensity() > 0.0 &&
         ( gravity_.size() > 0 || omega_ != nullptr );
}


void BodyLoad::resolve_ ( const Properties& globdat )
{
  if ( omega_ != nullptr )
  {
    FuncUtils::resolve ( *omega_, globdat );
  }
}


//-----------------------------------------------------------------------
//   getExtVector_
//-----------------------------------------------------------------------

void BodyLoad::getExtVector_

  ( const Vector&      fext,
    double             scale,
    const Properties&  globdat )

{
  const idx_t  nodeCount = shape_->nodeCount   ();
  const idx_t  ipCount   = shape_->ipointCount ();

  IdxVector    ielems    = egroup_.getIndices  ();
  IdxVector    inodes    ( nodeCount );
  IdxVector    idofs     ( nodeCount * rank_ );
  Matrix       coords    ( rank_, nodeCount );
  Matrix       xip       ( rank_, ipCount );
  Vector       w         ( ipCount );
  Vector       fe        ( nodeCount * rank_ );
  Vector       g         ( rank_ );
  Vector       b         ( rank_ );
  Vector       r         ( rank_ );
  Matrix       sfuncs    = shape_->getShapeFunctions ();

  const double rho       = material_->getDensity ();

  double       args[2];

  getTimeArgs_ ( args, globdat );

  // Gravity (constant) and the angular velocity at this time

  g = 0.0;

  if ( gravity_.size() > 0 )
  {
    g = gravity_;
  }

  double  omega2 = 0.0;

  if ( omega_ != nullptr )
  {
    const double  om = omega_->getValue ( args );

    omega2 = om * om;
  }

  for ( idx_t ie = 0; ie < ielems.size(); ie++ )
  {
    elems_.getElemNodes  ( inodes, ielems[ie] );
    nodes_.getSomeCoords ( coords, inodes );

    shape_->getIntegrationWeights      ( w,   coords );
    shape_->getGlobalIntegrationPoints ( xip, coords );

    if ( axisym_ )
    {
      axiWeights_ ( w, xip );
    }

    fe = 0.0;

    for ( idx_t ip = 0; ip < ipCount; ip++ )
    {
      // r_perp: from the rotation axis to the point

      if ( axisym_ )
      {
        r[0] = 0.0;
        r[1] = xip(1,ip);
      }
      else
      {
        for ( idx_t k = 0; k < rank_; k++ )
        {
          r[k] = xip(k,ip) - center_[k];
        }

        if ( rank_ == 3 )
        {
          const double  ra = r[0] * axis_[0] + r[1] * axis_[1] +
                             r[2] * axis_[2];

          for ( idx_t k = 0; k < 3; k++ )
          {
            r[k] -= ra * axis_[k];
          }
        }
      }

      const double  s = scale * rho * w[ip];

      for ( idx_t k = 0; k < rank_; k++ )
      {
        b[k] = g[k] + omega2 * r[k];
      }

      for ( idx_t a = 0; a < nodeCount; a++ )
      {
        for ( idx_t k = 0; k < rank_; k++ )
        {
          fe[a * rank_ + k] += s * sfuncs(a,ip) * b[k];
        }
      }
    }

    dofs_->getDofIndices ( idofs, inodes, dofTypes_ );

    fext[idofs] += fe;
  }
}


//-----------------------------------------------------------------------
//   makeNew & declare
//-----------------------------------------------------------------------

Ref<Model> BodyLoad::makeNew

  ( const String&      name,
    const Properties&  conf,
    const Properties&  props,
    const Properties&  globdat )

{
  return newInstance<Self> ( name, conf, props, globdat );
}


void BodyLoad::declare ()
{
  using jive::model::ModelFactory;

  ModelFactory::declare ( TYPE_NAME, & makeNew );
}
