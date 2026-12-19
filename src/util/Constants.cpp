/** @file Constants.cpp
 *  @brief Definitions of the constants declared in Constants.h.
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */


#include "util/Constants.h"

//-----------------------------------------------------------------------
//   constants
//-----------------------------------------------------------------------

//                                  1D  2D  3D
const int    STRAIN_COUNTS[4] = { 0, 1, 4, 6 };

// Other constants

const double PI               = 3.14159265358979323846;
const double PI3              = PI / 3.0;
const double ONE_THIRD        = 0.3333333333333333;
const double TWO_THIRD        = 0.6666666666666667;
const double EPS              = 1.e-16;
const double RAD_120          = 2.0 * PI / 3.0;
const double RAD_240          = 2.0 * RAD_120;