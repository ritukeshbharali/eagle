/** @file ModalModule.h
 *  @brief Lowest natural frequencies about the current equilibrium state,
 *         computed with SLEPc.
 *
 *  Only compiled if eagle is built with a PETSc that has SLEPc
 *  (`make opt PETSC=1`, see build/petsc.mk). To be placed after the solver in
 *  `extraModules`, because it needs the constraints and the state of the last
 *  step:
 *
 *  @code
 *    modal = "Modal"
 *    {
 *      when      = "abs(i - 10) < 0.5";   // default: after every step
 *      count     = 3;                      // number of modes
 *      precision = 1.e-8;                  // of the eigenvalues
 *      maxIter   = 100;
 *      omega     = "1680.";                // spin softening (default: none)
 *      axis      = [ 0., 0., 1. ];         // rotation axis
 *      options   = "-eps_type krylovschur"; // SLEPc options (default: none)
 *    };
 *  @endcode
 *
 *  The model must have a mass matrix: add
 *  `matrix2 = { type = "FEM"; symmetric = true; };` to the `Matrix` model.
 *
 *  **Variables** for the Sample module: `<module name>.freq[k]`, in cycles
 *  per unit of time, lowest first.
 *
 *  Author: R. Bharali, ritukesh.bharali@chalmers.se
 *
 *  Updates (when, what and who)
 *     - [31 December 2026] Created. (RB)
 *     - [31 December 2026] Uses the eigenvalue solvers of SLEPc. (RB)
 */

#ifndef MODAL_MODULE_H
#define MODAL_MODULE_H

#include <jive/app/Module.h>

using jem::Ref;
using jem::String;
using jem::util::Properties;
using jive::app::Module;

//-----------------------------------------------------------------------
//   class ModalModule
//-----------------------------------------------------------------------

/**
 * @brief Natural frequencies of the (prestressed) structure.
 *
 * Solves
 * \f[
 *   ( \mathbf{K} - \Omega^2 \mathbf{M} \mathbf{P} ) \boldsymbol{\phi}
 *     = \omega^2 \mathbf{M} \boldsymbol{\phi}
 * \f]
 * for the \f$\omega^2\f$ closest to zero. \f$\mathbf{K}\f$ is the tangent
 * matrix at the last converged state, with the stress stiffening of a large
 * strain model. \f$\mathbf{P}\f$ projects on the plane normal to the rotation
 * axis: the centrifugal force grows with the radial displacement (spin
 * softening). The Coriolis force is neglected.
 *
 * @par Constraints
 * The modes satisfy the constraints of the model, without their right hand
 * sides: \f$\boldsymbol{\phi} = \mathbf{C} \boldsymbol{\psi}\f$, with
 * \f$\boldsymbol{\psi}\f$ the DOFs that are not slaves. SLEPc gets the
 * matrices \f$\mathbf{C}^T \mathbf{K} \mathbf{C}\f$ and
 * \f$\mathbf{C}^T \mathbf{M} \mathbf{C}\f$. The slave DOFs are not in these
 * matrices, so there are no spurious modes.
 *
 * @par Symmetry
 * The problem is solved as a symmetric one. If \f$\mathbf{K}\f$ is not
 * symmetric, as with the Hencky strain model, its symmetric part is used. The
 * error of the frequencies is of second order in the part that is left out.
 *
 * @par Solver
 * The default is the Krylov-Schur method with shift-and-invert at zero and a
 * factorization by SuperLU_DIST. The property `options` can change this with
 * all options of SLEPc (`-eps_...`, `-st_...`). With `prefix` a module gets
 * its own options, as for the PETSc linear solver.
 *
 * With `PeriodicityConstraints` of type `Cyclic` only the modes in which all
 * sectors move alike (harmonic index 0) are found.
 */

class ModalModule : public Module
{
 public:

  typedef ModalModule       Self;   ///< This class
  typedef Module            Super;  ///< Base class

  static const char*        TYPE_NAME;       ///< "Modal"
  static const char*        WHEN_PROP;       ///< "when": condition on i and t
  static const char*        COUNT_PROP;      ///< "count": number of modes
  static const char*        PRECISION_PROP;  ///< "precision" of the eigenvalues
  static const char*        MAX_ITER_PROP;   ///< "maxIter"
  static const char*        OMEGA_PROP;      ///< "omega": angular velocity, f(i, t)
  static const char*        AXIS_PROP;       ///< "axis": rotation axis
  static const char*        OPTIONS_PROP;    ///< "options": SLEPc options
  static const char*        PREFIX_PROP;     ///< "prefix" of the options

  explicit                  ModalModule

    (const String&            name);

  virtual Status            init

    (const Properties&        conf,
     const Properties&        props,
     const Properties&        globdat) override;

  virtual Status            run

    (const Properties&        globdat) override;

  virtual void              shutdown

    (const Properties&        globdat) override;

  static Ref<Module>        makeNew

    (const String&            name,
     const Properties&        conf,
     const Properties&        props,
     const Properties&        globdat);

  /// Register the type name `Modal`.
  static void               declare ();

 protected:

  virtual                  ~ModalModule ();

 private:

  class                     RunData_;

  Ref<RunData_>             data_;
};

#endif
