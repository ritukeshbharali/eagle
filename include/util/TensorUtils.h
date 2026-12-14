
/** @file TensorUtils.h
 *  @brief Tensor algebra (products, identities) and conversions
 *         between tensors and Voigt vectors and matrices.
 *
 *  Tensors are jem arrays: 2nd order as Matrix (rank x rank or 3 x 3),
 *  4th order as Quadix. Voigt order: 2D {xx, yy, zz, xy}, 3D {xx, yy,
 *  zz, xy, yz, zx}. Strain vectors use engineering shear components
 *  (gamma = 2 eps), stress vectors the tensor components (see
 *  Material.h).
 *
 *  Updates (when, what and who)
 *     - [05 October 2026], fixed bug in voigt2tensorRankStress and
 *       voigt2tensorRankStrain. (2,2) or zz component is removed from
 *       2D case.
 */

#ifndef TENSOR_UTILS_H
#define TENSOR_UTILS_H

#include <jem/base/System.h>
#include <jem/numeric/algebra/utilities.h>
#include "util/Arrays.h"

using jem::String;

/// Tensor algebra and tensor / Voigt conversions.
namespace tensorUtils

{

//-----------------------------------------------------------------------
//   public functions (common)
//-----------------------------------------------------------------------

/// @brief Trace a_ii of a square matrix.
double trace

  ( const Matrix&    a  );

/// @brief Outer product of vectors, c_ij = a_i b_j.
Matrix otimes

  ( const Vector&    a,
    const Vector&    b );

/// @brief Outer product of 2nd order tensors, c_ijkl = a_ij b_kl.
Quadix otimes

  ( const Matrix&    a,
    const Matrix&    b );

/// @brief Upper outer product, c_ijkl = a_ik b_jl.
Quadix otimesu

  ( const Matrix&    a,
    const Matrix&    b );

/// @brief Lower outer product, c_ijkl = a_il b_jk.
Quadix otimesl

  ( const Matrix&    a,
    const Matrix&    b );

/// @brief Double contraction of 2nd order tensors, a_ij b_ij.
double doubleDot

  ( const Matrix&    a,
    const Matrix&    b );

/// @brief Double contraction of a 4th and a 2nd order tensor,
///        c_ij = a_ijkl b_kl.
Matrix doubleDot

  ( const Quadix&    a,
    const Matrix&    b );

/// @brief 2nd order identity, delta_ij, of size rnk x rnk.
Matrix getI2

  ( const int      rnk );

/// @brief Symmetric 4th order identity,
///        (delta_ik delta_jl + delta_il delta_jk) / 2.
Quadix getSymI4

  ( const int      rnk );

/// @brief Symmetric deviatoric 4th order identity,
///        getSymI4 - (1/3) delta_ij delta_kl.
Quadix getSymI4Dev

  ( const int      rnk );


//-----------------------------------------------------------------------
//   public functions (mechanics)
//-----------------------------------------------------------------------

/**
 * @brief Voigt matrix of a 4th order tensor (A_ijkl to M_pq).
 *
 * Shear entries are symmetrized, so that M maps an engineering
 * strain vector to a stress vector, as a material tangent does.
 *
 * @param A         4th order tensor (3 x 3 x 3 x 3)
 * @param strCount  4 (2D) or 6 (3D)
 */
Matrix tensor2voigt

  (  const Quadix&   A,
     const int       strCount );

/**
 * @brief Voigt strain vector (engineering shear) of a 2nd order
 *        tensor. zz is filled only if @p A is 3 x 3.
 */
Vector tensor2voigtStrain

  (  const Matrix&   A,
     const int       strCount );

/**
 * @brief Voigt stress vector (tensor shear) of a 2nd order tensor.
 *        zz is filled only if @p A is 3 x 3.
 */
Vector tensor2voigtStress

  (  const Matrix&   A,
     const int       strCount );

/// @brief 3 x 3 tensor of a Voigt strain vector (size 4 or 6); the
///        engineering shear components are halved.
Matrix voigt2tensorStrain

  (  const Vector&   c   );

/// @brief 3 x 3 tensor of a Voigt stress vector (size 4 or 6).
Matrix voigt2tensorStress

  (  const Vector&   c   );

/// @brief Tensor of a Voigt strain vector, of the size of the rank:
///        2 x 2 for 4 components (zz dropped), 3 x 3 for 6.
Matrix voigt2tensorRankStrain

  (  const Vector&   c   );

/// @brief Tensor of a Voigt stress vector, of the size of the rank:
///        2 x 2 for 4 components (zz dropped), 3 x 3 for 6.
Matrix voigt2tensorRankStress

  (  const Vector&   c   );

/// @brief Halve the shear components of a Voigt strain vector
///        (engineering to tensor shear).
Vector engng2tensorial

  (  const Vector&   c   );

/// @brief Copy the first 4 components of a stress vector.
Vector fill2Dstress

  (  const Vector&   a   );

/// @brief Copy the first 4 components of a strain vector.
Vector fill2Dstrain

  (  const Vector&   a   );

/// @brief Copy the upper-left 4 x 4 block of a matrix.
Matrix fill2Dmatrix

  (  const Matrix&   A   );

/// @brief Extend a 2D stress vector to 3D (yz = zx = 0).
Vector fill3Dstress

  (  const Vector&   a   );

/// @brief Extend a 2D engineering strain vector to a 3D vector with
///        tensor shear components (yz = zx = 0).
Vector fill3Dtensorialstrain

  (  const Vector&   a   );

/// @brief Extend a 2D strain vector to 3D (yz = zx = 0).
Vector fill3Dstrain

  (  const Vector&   a   );


}






#endif
