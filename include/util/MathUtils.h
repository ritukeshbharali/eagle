/*
 *  Some basic functions common to most FE models and
 *  post-processing operations are implemented. Almost
 *  all functions are built on top of codes by written
 *  by Vinh Phu Nguyen and Frans van der Meer.
 *
 *  Modified for eagle; see the list of updates below.
 */

/** @file MathUtils.h
 *  @brief Scalar helper functions (Macaulay brackets, Heaviside, sign)
 *         and solvers for linear, quadratic and cubic equations.
 *
 *  Updates (when, what and who)
 *     - [14 December 2026] First version in the eagle repository. (RB)
 */


#ifndef MATH_UTILS_H
#define MATH_UTILS_H

#include "util/Arrays.h"

//========================================================================
//   Basic functions
//========================================================================

/// @brief Positive Macaulay bracket: \<x\>+ = (x + |x|) / 2.
double macaulayP  ( double x );

/// @brief Negative Macaulay bracket: \<x\>- = (x - |x|) / 2.
double macaulayN  ( double x );

/// @brief Heaviside function of x: 1 if x >= 0, else 0.
double heavisideP ( double x );

/// @brief Heaviside function of -x: 1 if x <= 0, else 0.
double heavisideN ( double x );

/// @brief Sign of x: 1, -1 or 0.
int    sign       ( double x );

//========================================================================
//   Solve algebraic equations
//========================================================================

/**
 * @brief Solve the linear equation a x + b = 0.
 *
 * @param ans  The root -b/a (output). a must not be zero.
 * @param a    Coefficient of x
 * @param b    Constant term
 */
void                  solveLinearEqn

  ( double&      ans,
    const double a,
    const double b );

/**
 * @brief Solve the quadratic equation a x^2 + b x + c = 0.
 *
 * If |a| < EPS the equation is solved as a linear one and @p ans gets
 * one entry; otherwise it gets the two real roots.
 *
 * @param ans  Roots (output, resized to 1 or 2)
 * @param a    Coefficient of x^2
 * @param b    Coefficient of x
 * @param c    Constant term
 *
 * @throws jem::Error if the roots are complex
 */
void                  solveQuadEqn

  ( Vector&      ans,
    const double a,
    const double b,
    const double c );

/**
 * @brief Solve the cubic equation a x^3 + b x^2 + c x + d = 0 for
 *        real roots.
 *
 * Meant for characteristic polynomials of symmetric tensors, which
 * have three real roots; these are found with the trigonometric
 * method. Leading coefficients smaller than EPS reduce the equation
 * to a quadratic or linear one. Entries of @p ans that are not roots
 * are set to NaN.
 *
 * @param ans  Roots (output)
 * @param a    Coefficient of x^3
 * @param b    Coefficient of x^2
 * @param c    Coefficient of x
 * @param d    Constant term
 *
 * @return The number of roots stored in @p ans (0 to 3)
 */
idx_t                 solveCubicEqn

  ( Vec3&            ans,
    const double     a,
    const double     b,
    const double     c,
    const double     d);

#endif

