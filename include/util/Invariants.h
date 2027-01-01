/*
 *  Copyright (C) 2013 TU Delft. All rights reserved.
 *
 *  Object for computation of stress or strain invariants
 *  It works on a member vector vec_ in Voigt notation
 *  The derived class StrainInvariants removes the factor 2 from
 *      engineering shear strain
 *
 *  Author: F.P. van der Meer
 *  Date: March 2013
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file Invariants.h
 *  @brief Invariants, their gradients and the principal values of a
 *         symmetric 2nd order tensor given in Voigt form.
 *
 *  The input is a 2D (4 components: xx, yy, zz, xy) or 3D
 *  (6 components: xx, yy, zz, xy, yz, zx) Voigt vector. Strains with
 *  engineering shear components are converted to tensor components
 *  when `isStrain` is true. Gradients are returned as Vec6 (3D layout)
 *  and are derivatives with respect to the tensor components.
 *
 *  Authors: F.P. van der Meer
 *           R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [XX YYYY 2022],
 */

#ifndef INVARIANTS_H
#define INVARIANTS_H

/* Include jem and jive headers */

#include "util/Arrays.h"

//=======================================================================
//   class Invariants
//=======================================================================

/**
 * @brief Invariants of a stress or strain tensor in Voigt form.
 *
 * With s the tensor:
 *  - I1 = tr(s)
 *  - I2 = (tr(s)^2 - tr(s.s)) / 2
 *  - I3 = det(s)
 *  - J2 = dev(s) : dev(s) / 2
 */

class Invariants
{
 public:

  /**
   * @brief Constructor.
   *
   * @param vec       Voigt vector, size 4 (2D) or 6 (3D)
   * @param isStrain  true if @p vec has engineering shear components,
   *                  which are then halved
   */
  Invariants ( const Vector& vec,
               const bool    isStrain );

  // Compute invariants

  double getI1     ();  ///< First invariant, tr(s)
  double getI2     ();  ///< Second invariant, (tr(s)^2 - tr(s.s)) / 2
  double getI3     ();  ///< Third invariant, det(s)
  double getJ2     ();  ///< Second invariant of the deviator

  // Compute derivatives of invariants

  Vec6 getGradI1 ();  ///< dI1/ds in 3D Voigt layout
  Vec6 getGradI2 ();  ///< dI2/ds in 3D Voigt layout
  Vec6 getGradI3 ();  ///< dI3/ds in 3D Voigt layout
  Vec6 getGradJ2 ();  ///< dJ2/ds in 3D Voigt layout

  // Compute the principal values

  /**
   * @brief Principal values, the roots of the characteristic
   *        polynomial (not sorted).
   */
  Vec3   getPrincipalValues ();

  /**
   * @brief Principal values, written into @p princ (size 3).
   */
  void   getPrincipalValues ( const Vector& princ );

 private:

  Vec6  v6_;  ///< Tensor components in 3D Voigt layout (tensor shear)

};

#endif
