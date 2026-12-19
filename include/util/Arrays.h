/** @file Arrays.h
 *  @brief Using declarations and short type names for jem/jive arrays
 *         and fixed size tuples.
 *
 *  Include this header to get the common array types (Vector, Matrix,
 *  Cubix, IdxVector, ...) without the namespace, and the short names
 *  Vec3, Mat3, Mat6, ... for jem::Tuple types, which are stored on the
 *  stack and are faster than jem::Array for small fixed sizes.
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */

#ifndef ARRAYS_H
#define ARRAYS_H

#include <jem/base/Array.h>
#include <jem/base/Tuple.h>
#include <jive/Array.h>

//=======================================================================
//   using declarations
//=======================================================================

using jem::idx_t;
using jem::Array;
using jem::Tuple;
using jive::Vector;
using jive::IntVector;
using jive::Matrix;
using jive::Cubix;
using jive::IdxVector;
using jive::IntMatrix;
using jive::StringVector;

//=======================================================================
//   typedefs (Tuples)
//=======================================================================

// Some handy alias(es) to avoid some typing

typedef Tuple<double,3>       Vec3;   ///< Fixed size vector of 3 doubles
typedef Tuple<double,4>       Vec4;   ///< Fixed size vector of 4 doubles (2D Voigt)
typedef Tuple<double,6>       Vec6;   ///< Fixed size vector of 6 doubles (3D Voigt)
typedef Tuple<double,3,3>     Mat3;   ///< Fixed size 3 x 3 matrix (2nd order tensor)
typedef Tuple<double,4,4>     Mat4;   ///< Fixed size 4 x 4 matrix (2D Voigt tangent)
typedef Tuple<double,6,6>     Mat6;   ///< Fixed size 6 x 6 matrix (3D Voigt tangent)
typedef Tuple<double,6,3>     Mat63;  ///< Fixed size 6 x 3 matrix

//=======================================================================
//   typedefs (Arrays)
//=======================================================================

// Some handy alias(es) to avoid some typing

typedef Array<double,4> Quadix;  ///< Dynamic 4D array of doubles (4th order tensors)

#endif
