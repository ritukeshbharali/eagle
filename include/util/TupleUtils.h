/*
 *  Implements operations on Tuples (fixed size arrays).
 *
 *  Originally written by Frans van der Meer.
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file TupleUtils.h
 *  @brief Conversions between jive arrays and fixed size Tuples, and
 *         products of 6 x 6 Voigt matrices and vectors.
 *         Originally written by Frans van der Meer.
 *
 *  Vec6 and Mat6 are the 3D Voigt vector and matrix types of Arrays.h.
 *  The products copy their arguments into jive Arrays and call
 *  jem::numeric::matmul.
 *
 *  Updates (when, what and who)
 *     - [XX YYYY 2022],
 */

#ifndef TUPLE_UTILS_H
#define TUPLE_UTILS_H

#include "util/Arrays.h"

//-----------------------------------------------------------------------
//   public functions
//-----------------------------------------------------------------------

/// @brief Copy a 6 x 6 matrix into a Mat6.
void            m6_to_tt6

  (       Mat6&   tt6,
          const Matrix& m6  );

/// @brief Copy a Mat6 into a 6 x 6 matrix (which must have that size).
void            tt6_to_m6

  ( const Matrix& m6,
    const Mat6&   tt6 );

/// @brief Copy the first 6 entries of a vector into a Vec6.
void v6_to_t6

  (       Vec6&   t6,
          const Vector& v6 );

/// @brief Return the first 6 entries of a vector as a Vec6.
Vec6 v6_to_t6

  ( const Vector& v6 );

/// @brief Copy a Vec6 into a vector of size 6.
void t6_to_v6

  ( const Vector& v6,
    const Vec6&   t6 );

/// @brief Copy the first 4 entries (2D Voigt layout) of a Vec6 into a
///        vector of size 4.
void t6_to_v4

  ( const Vector& v4,
    const Vec6&   t6 );

/// @brief Matrix-vector product, mat * t6.
Vec6 tmatmul

  ( const Matrix& mat,
    const Vec6&   t6 );

/// @brief Vector-matrix product, t6^T * mat.
Vec6 tmatmul

  ( const Vec6&   t6,
    const Matrix& mat );

/// @brief Vector-matrix product, t6^T * tt6.
Vec6 tmatmul

  ( const Vec6&   t6,
    const Mat6&   tt6 );

/// @brief Matrix-vector product, tt6 * t6.
Vec6 tmatmul

  ( const Mat6&   tt6,
    const Vec6&   t6 );

/// @brief Outer (dyadic) product, t0 t1^T.
Mat6 tmatmul

  ( const Vec6&   t0,
    const Vec6&   t1  );

/// @brief Matrix product, tt6 * mat.
Mat6 tmatmul

  ( const Mat6&     tt6,
    const Matrix&   mat  );

/// @brief Matrix product, mat * tt6.
Mat6 tmatmul

  ( const Matrix&   mat,
    const Mat6&     tt6  );

/// @brief Matrix product, tt6_1 * tt6_2.
Mat6 tmatmul

  ( const Mat6&     tt6_1,
    const Mat6&     tt6_2  );

/// @brief Dot product of a vector of size 6 and a Vec6.
double tdot

  ( const Vector&   v6,
    const Vec6&     t6 );

/// @brief Dot product of a Vec6 and a vector of size 6.
double tdot

  ( const Vec6&     t6,
    const Vector&   v6 );

#endif
