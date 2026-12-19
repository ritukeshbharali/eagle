/** @file Constants.h
 *  @brief Numerical constants shared by the materials and models.
 *
 *  The values are defined in Constants.cpp.
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */


#ifndef CONSTANTS_H
#define CONSTANTS_H

//-----------------------------------------------------------------------
//   constants
//-----------------------------------------------------------------------

/// Number of Voigt strain components, indexed by rank: {0, 1, 4, 6}
extern const int      STRAIN_COUNTS[4];
extern const double   PI;         ///< pi
extern const double   PI3;        ///< pi / 3
extern const double   ONE_THIRD;  ///< 1 / 3
extern const double   TWO_THIRD;  ///< 2 / 3
extern const double   EPS;        ///< 1e-16: tolerance used to detect zero values
extern const double   RAD_120;    ///< 120 degrees in radians (2 pi / 3)
extern const double   RAD_240;    ///< 240 degrees in radians (4 pi / 3)

#endif

