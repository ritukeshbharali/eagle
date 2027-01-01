/** @file TestPetsc.cpp
 *  @brief Unit tests of the PETSc linear solver (PetscSolver).
 *
 *   - Small systems of equations with a known solution, or compared
 *     with jive's SparseLU: symmetric and non-symmetric matrices,
 *     constraints, new matrix values and structure, options, prefixes
 *     and failure to converge.
 *   - An elastic and a Neo-Hookean bar, solved by Nonlin with PETSc.
 *
 *  Needs PETSc. Build and run:
 *    cd tests/unittest
 *    make test petsc
 *
 *  The program exits with a non-zero status if any check fails.
 *
 *  Updates (when, what and who)
 *     - [19 December 2026] Created. (RB)
 */

#include <jive/algebra/AbstractMatrix.h>
#include <jive/algebra/StdVectorSpace.h>
#include <jive/app/Module.h>
#include <jive/app/ModuleFactory.h>
#include <jive/solver/Solver.h>
#include <jive/solver/SolverFactory.h>
#include <jive/solver/SolverInfo.h>
#include <jive/solver/SolverParams.h>
#include <jive/solver/declare.h>
#include <jive/util/XDofSpace.h>

#include "TestFixture.h"

#include "solvers/linear/PetscSolver.h"

#if defined(WITH_SLEPC)
#include "solvers/eigen/ModalModule.h"
#endif

using namespace test;

using jem::newInstance;
using jive::algebra::FlexMatrixBuilder;
using jive::algebra::StdVectorSpace;
using jive::app::Module;
using jive::solver::PetscSolver;
using jive::solver::Solver;
using jive::solver::SolverFactory;
using jive::solver::SolverInfo;
using jive::solver::SolverParams;
using jive::util::Constraints;
using jive::util::Globdat;
using jive::util::XDofSpace;

static const char* LU = "-ksp_type preonly -pc_type lu";  ///< PETSc options for a direct solver

//-----------------------------------------------------------------------
//   class Chain: a chain of n DOFs
//-----------------------------------------------------------------------

/// The tridiagonal matrix [-1 - c, 2 + d, -1 + c], symmetric if c = 0.

class Chain
{
 public:

  Fixture                 fx;     ///< Nodes and global data
  Ref<XDofSpace>          dofs;   ///< One DOF `u` per node
  Ref<Constraints>        cons;   ///< Constraints of the DOFs
  Ref<FlexMatrixBuilder>  mb;     ///< Builder of the matrix
  idx_t                   n;      ///< Number of DOFs

  /// Create a chain of `count` DOFs, with an empty matrix.

  explicit Chain (idx_t count) : n (count)
  {
    for (idx_t i = 0; i < n; i++)
    {
      fx.addNode({(double) i});
    }

    dofs = XDofSpace::get(fx.nodes.getData(), fx.globdat);

    const idx_t itype = dofs->addType("u");

    for (idx_t i = 0; i < n; i++)
    {
      dofs->addDof(i, itype);
    }

    cons = newInstance<Constraints>(dofs);
    mb   = newInstance<FlexMatrixBuilder>("mb");

    mb->setShape(n, n);
  }

  /// Set the entries of the matrix.

  void fill (double d, double c)
  {
    for (idx_t i = 0; i < n; i++)
    {
      mb->setValue(i, i, 2.0 + d);

      if (i > 0)
      {
        mb->setValue(i, i - 1, -1.0 - c);
      }

      if (i < n - 1)
      {
        mb->setValue(i, i + 1, -1.0 + c);
      }
    }

    mb->updateMatrix();
  }

  /// A solver with the given type and, for PETSc, options.

  Ref<Solver> solver

    (const char* type, const char* options = "",
     bool constrained = false, const char* prefix = "",
     idx_t maxIter = 1000)

  {
    Properties conf ("conf");
    Properties props("props");
    Properties p = props.makeProps("solver");

    p.set("type",      type);
    p.set("precision", 1.0e-10);

    if (String(type) == "PETSc")
    {
      p.set("options", options);
      p.set("prefix",  prefix);
      p.set("maxIter", maxIter);
    }

    Properties params = SolverParams::newInstance(
      Ref<jive::algebra::AbstractMatrix>(mb->getMatrix()),
      newInstance<StdVectorSpace>(dofs),
      constrained ? cons : Ref<Constraints>());

    Ref<Solver> s = SolverFactory::newInstance(
      type, "solver", conf, props, params, fx.globdat);

    s->configure(props);

    return s;
  }

  /// A solution without symmetry, and the product of the matrix and x.

  Vector exact () const
  {
    Vector x(n);

    for (idx_t i = 0; i < n; i++)
    {
      x[i] = 1.0 + 0.1 * (double) (i * i);
    }

    return x;
  }

  /// The product A x.

  Vector matmul (const Vector& x) const
  {
    Vector y(n);

    mb->getMatrix()->matmul(y, x);

    return y;
  }

  /// Relative error of the solution of A x = A exact().

  double error (const Ref<Solver>& s) const
  {
    Vector x = exact();
    Vector y(n);

    y = 0.0;
    s->solve(y, matmul(x));

    return maxAbs(Vector(y - x)) / maxAbs(x);
  }
};

/// Number of iterations of the last solve; -1 if not known.

static idx_t iterCount (const Ref<Solver>& s)
{
  Properties info("info");
  idx_t      k = -1;

  s->getInfo(info);
  info.find(k, SolverInfo::ITER_COUNT);

  return k;
}

//-----------------------------------------------------------------------
//   bar, solved with the module Nonlin
//-----------------------------------------------------------------------

/// Bar [0, 1] x [0, 1] of 2 nx Triangle3, stretched to `disp` in one step.
/// The sides are free. Returns the state vector.

static Vector bar

  (const char* type, const char* matType, double disp,
   const char* solverType, const char* options)

{
  const idx_t nx = 4;

  Fixture     fx;

  for (idx_t j = 0; j < 2; j++)
  {
    for (idx_t i = 0; i <= nx; i++)
    {
      fx.addNode({(double) i / (double) nx, (double) j});
    }
  }

  for (idx_t i = 0; i < nx; i++)
  {
    fx.addElem({i, i + 1, nx + 2 + i});
    fx.addElem({i, nx + 2 + i, nx + 1 + i});
  }

  fx.elemGroupAll();
  fx.nodeGroup("left",   {0, nx + 1});
  fx.nodeGroup("right",  {nx, 2 * nx + 1});
  fx.nodeGroup("corner", {0});

  Properties m = fx.props.makeProps("model");

  m.set("type", "Matrix");
  m.makeProps("matrix").set("type",      "FEM");
  m.makeProps("matrix").set("symmetric", true);

  Properties multi = m.makeProps("model");

  multi.set("type",   "Multi");
  multi.set("models", strings({"bulk", "cons"}));

  Properties b = multi.makeProps("bulk");

  b.set("type",     type);
  b.set("elements", "all");
  b.makeProps("shape").set("type",      "Triangle3");
  b.makeProps("shape").set("intScheme", "Gauss1");

  Properties mat = b.makeProps("material");

  mat.set("type", matType);

  if (String(matType) == "NeoHooke")
  {
    mat.set("state",  "PLANE_STRAIN");
    mat.set("lambda", 40.0);
    mat.set("mu",     40.0);
  }
  else
  {
    mat.set("state",   "PLANE_STRESS");
    mat.set("young",   100.0);
    mat.set("poisson", 0.3);
  }

  Properties c = multi.makeProps("cons");

  c.set("type",       "Dirichlet");
  c.set("nodeGroups", strings({"left", "corner", "right"}));
  c.set("dofs",       strings({"ux",   "uy",     "ux"}));
  c.set("factors",    makeVector({0.0, 0.0, 1.0}));
  c.set("stepSize",   disp);

  Properties s = fx.props.makeProps("solver");

  s.set("type",      "Nonlin");
  s.set("precision", 1.0e-9);

  Properties l = s.makeProps("solver");

  l.set("type", solverType);

  if (String(solverType) == "PETSc")
  {
    l.set("precision", 1.0e-11);
    l.set("options",   options);
  }

  fx.init();

  Ref<Module> mod = jive::app::ModuleFactory::newInstance(
    "Nonlin", "solver", fx.conf, fx.props, fx.globdat);

  mod->configure(fx.props, fx.globdat);
  mod->init(fx.conf, fx.props, fx.globdat);
  mod->run(fx.globdat);

  Vector u(fx.state().clone());

  // The error of the linear elastic solution in the plane stress bar

  if (String(matType) == "Hooke")
  {
    double err = 0.0;

    for (idx_t a = 0; a < fx.nodes.size(); a++)
    {
      Vector X(2);

      fx.nodes.getNodeCoords(X, a);

      err = std::max(err, std::abs(u[fx.dof(a, "ux")] - disp * X[0]));
      err = std::max(err, std::abs(u[fx.dof(a, "uy")] + 0.3 * disp * X[1]));
    }

    check("ux = e x, uy = -nu e y", err, 0.0, 1.0e-10);
  }

  mod->shutdown(fx.globdat);

  return u;
}

#if defined(WITH_SLEPC)

//-----------------------------------------------------------------------
//   axialModes, computed with the module Modal
//-----------------------------------------------------------------------

/// The first two axial frequencies of the bar [0, 10] x [0, 1], fixed at
/// x = 0, with E = 100, rho = 4 and uy = 0. The spin axis is z. If `tied`, the
/// top nodes are slaves of the bottom nodes.

static Vector axialModes (const char* omega, bool tied)
{
  const idx_t nx = 80;

  Fixture     fx;
  IdxVector   all(2 * (nx + 1));

  for (idx_t j = 0; j < 2; j++)
  {
    for (idx_t i = 0; i <= nx; i++)
    {
      fx.addNode({10.0 * (double) i / (double) nx, (double) j});

      all[j * (nx + 1) + i] = j * (nx + 1) + i;
    }
  }

  for (idx_t i = 0; i < nx; i++)
  {
    fx.addElem({i, i + 1, nx + 2 + i});
    fx.addElem({i, nx + 2 + i, nx + 1 + i});
  }

  fx.elemGroupAll();
  fx.nodeGroup("left",     {0, nx + 1});
  fx.nodeGroup("allNodes", all);

  Properties m = fx.props.makeProps("model");

  m.set("type", "Matrix");

  for (const char* name : { "matrix", "matrix2" })
  {
    m.makeProps(name).set("type",      "FEM");
    m.makeProps(name).set("symmetric", true);
  }

  Properties multi = m.makeProps("model");

  multi.set("type",   "Multi");
  multi.set("models", strings({"bulk", "cons"}));

  Properties b = multi.makeProps("bulk");

  b.set("type",     "SmallStrainContinuum");
  b.set("elements", "all");
  b.makeProps("shape").set("type",      "Triangle3");
  b.makeProps("shape").set("intScheme", "Gauss1");

  Properties mat = b.makeProps("material");

  mat.set("type",    "Hooke");
  mat.set("state",   "PLANE_STRESS");
  mat.set("young",   100.0);
  mat.set("poisson", 0.0);
  mat.set("rho",     4.0);

  // The prescribed displacement must not matter

  Properties c = multi.makeProps("cons");

  c.set("type",       "Dirichlet");
  c.set("nodeGroups", strings({"left", "allNodes"}));
  c.set("dofs",       strings({"ux",   "uy"}));
  c.set("factors",    makeVector({1.0, 0.0}));
  c.set("stepSize",   0.1);

  Properties s = fx.props.makeProps("solver");

  s.set("precision", 1.0e-8);
  s.makeProps("solver").set("type", "SkylineLU");

  Properties q = fx.props.makeProps("modal");

  q.set("count", 2);
  q.set("omega", omega);

  fx.init();

  if (tied)
  {
    Ref<Constraints> cons = Constraints::get(fx.dofs, fx.globdat);

    for (idx_t i = 1; i <= nx; i++)
    {
      cons->addConstraint(fx.dof(nx + 1 + i, "ux"), fx.dof(i, "ux"), 1.0);
    }
  }

  for (const char* name : { "solver", "modal" })
  {
    Ref<Module> mod = jive::app::ModuleFactory::newInstance(
      String(name) == "modal" ? "Modal" : "Nonlin", name,
      fx.conf, fx.props, fx.globdat);

    mod->configure(fx.props, fx.globdat);
    mod->init(fx.conf, fx.props, fx.globdat);
    mod->run(fx.globdat);
    mod->shutdown(fx.globdat);
  }

  Vector freq;

  Globdat::getVariables("modal", fx.globdat).get(freq, "freq");

  return freq;
}

#endif

//-----------------------------------------------------------------------
//   main
//-----------------------------------------------------------------------

/// Run all checks; the exit status is non-zero if any check fails.

int main ()
{
  return run([]()
  {
    jive::solver::declareSolvers();
    PetscSolver::declare();

#if defined(WITH_SLEPC)
    ModalModule::declare();

    block("Modal: axial frequencies of a fixed-free bar", [&]()
    {
      // f = (2 k - 1) sqrt(E / rho) / (4 L). With uy = 0 and the axis z,
      // spin softening lowers omega^2 by exactly Omega^2; above the first
      // frequency the state is unstable, which gives a negative value.

      // One session for all runs: the SuperLU_DIST interface of PETSc 3.26
      // fails if PETSc is stopped and started again

      jive::solver::PetscSession  session;

      const double pi = std::acos(-1.0);
      const double f1 = 5.0 / 40.0;

      Vector f  = axialModes("0.",  false);
      Vector g  = axialModes("0.5", false);
      Vector h  = axialModes("1.",  false);
      Vector t  = axialModes("0.",  true);
      double w1 = 2.0 * pi * f[0];
      double w2 = 2.0 * pi * f[1];

      check("first frequency",  f[0], f1,       1.0e-4);
      check("second frequency", f[1], 3.0 * f1, 1.0e-3);
      check("spin softening 1", g[0],
            std::sqrt(w1 * w1 - 0.25) / (2.0 * pi), 1.0e-7);
      check("spin softening 2", g[1],
            std::sqrt(w2 * w2 - 0.25) / (2.0 * pi), 1.0e-7);
      check("unstable: negative", h[0],
            -std::sqrt(1.0 - w1 * w1) / (2.0 * pi), 1.0e-7);
      check("tied nodes: first frequency",  t[0], f1,       1.0e-4);
      check("tied nodes: second frequency", t[1], 3.0 * f1, 1.0e-3);
    });
#endif

    block("PETSc: symmetric matrix", [&]()
    {
      Chain chain(20);

      chain.fill(0.1, 0.0);

      check("LU",          chain.error(chain.solver("PETSc", LU)), 0.0);
      check("CG + Jacobi", chain.error(chain.solver(
        "PETSc", "-ksp_type cg -pc_type jacobi")), 0.0, 1.0e-8);
    });

    block("PETSc: non-symmetric matrix", [&]()
    {
      Chain chain(20);

      chain.fill(0.1, 0.5);

      check("LU",            chain.error(chain.solver("PETSc", LU)), 0.0);
      check("GMRES + Jacobi", chain.error(chain.solver(
        "PETSc", "-ksp_type gmres -pc_type jacobi")), 0.0, 1.0e-8);
    });

    // u0 = 0.5, u7 = 2 u3 + 0.1, u9 = u4 - u5: compared with SparseLU

    block("PETSc: prescribed values and master-slave constraints", [&]()
    {
      Chain chain(12);

      chain.fill(0.2, 0.3);

      chain.cons->addConstraint(0, 0.5);
      chain.cons->addConstraint(7, 0.1, 3, 2.0);
      chain.cons->addConstraint(9, makeIdx({4, 5}), makeVector({1.0, -1.0}));
      chain.cons->compress();

      Vector f = chain.exact();
      Vector u(chain.n), v(chain.n);

      u = 0.0;
      v = 0.0;

      chain.solver("SparseLU", "", true)->solve(v, f);
      chain.solver("PETSc",    LU, true)->solve(u, f);

      check("same as SparseLU", maxAbs(Vector(u - v)) / maxAbs(v), 0.0);
      check("u0", u[0], 0.5);
      check("u7 = 2 u3 + 0.1", u[7], 2.0 * u[3] + 0.1);
      check("u9 = u4 - u5",    u[9], u[4] - u[5]);
      checkTrue("not trivial", std::abs(u[3]) > 1.0e-3);
    });

    // u1 = 2 u2, u2 = 0.5 u3 + 0.1

    block("PETSc: chained constraints", [&]()
    {
      Chain chain(6);

      chain.fill(0.2, 0.0);
      chain.cons->addConstraint(1, 2, 2.0);
      chain.cons->addConstraint(2, 0.1, 3, 0.5);

      Vector f = chain.exact();
      Vector u(chain.n), v(chain.n);

      u = 0.0;
      v = 0.0;

      chain.solver("SparseLU", "", true)->solve(v, f);
      chain.solver("PETSc",    LU, true)->solve(u, f);

      check("same as SparseLU", maxAbs(Vector(u - v)) / maxAbs(v), 0.0);
      check("u1 = 2 u2",         u[1], 2.0 * u[2]);
      check("u2 = 0.5 u3 + 0.1", u[2], 0.5 * u[3] + 0.1);
    });

    // One solver, used again after the matrix has changed

    block("PETSc: new matrix values and a new structure", [&]()
    {
      Chain chain(10);

      chain.fill(0.1, 0.0);

      Ref<Solver> s = chain.solver("PETSc", LU);

      check("first solve", chain.error(s), 0.0);
      check("same matrix", chain.error(s), 0.0);

      chain.fill(3.0, 0.4);
      check("new values", chain.error(s), 0.0);
      check("one iteration: the LU is up to date",
            (double) iterCount(s), 1.0);

      chain.mb->setValue(0, chain.n - 1, 0.7);
      chain.mb->updateMatrix();
      check("new structure", chain.error(s), 0.0);
    });

    block("PETSc: two solvers with their own prefix", [&]()
    {
      Chain chain(20);

      chain.fill(0.1, 0.0);

      Ref<Solver> a = chain.solver("PETSc", LU, false, "a_");
      Ref<Solver> b = chain.solver(
        "PETSc", "-ksp_type cg -pc_type none", false, "b_");

      check("a", chain.error(a), 0.0);
      check("b", chain.error(b), 0.0, 1.0e-8);
      check("a: 1 iteration (LU)", (double) iterCount(a), 1.0);
      checkTrue("b: more than 1 iteration (CG)", iterCount(b) > 1);
    });

    block("PETSc: properties and failure to converge", [&]()
    {
      Chain chain(50);

      chain.fill(0.0, 0.0);

      const char* cg = "-ksp_type cg -pc_type none";

      Ref<Solver> s = chain.solver("PETSc", cg, false, "c_", 3);
      Properties  conf("conf");
      String      options, prefix;

      s->getConfig(conf);
      conf.getProps("solver").get(options, "options");
      conf.getProps("solver").get(prefix,  "prefix");

      checkTrue("options", options == cg);
      checkTrue("prefix",  prefix == "c_");
      checkTrue("maxIter exceeded: throws", throws([&]()
      {
        chain.error(s);
      }));
    });

    // The solvers are destroyed at the end of each block, so that
    // PETSc is stopped and started again between the blocks

    block("PETSc: elastic bar with Nonlin", [&]()
    {
      bar("SmallStrainContinuum", "Hooke", 0.1, "PETSc", LU);
      bar("SmallStrainContinuum", "Hooke", 0.1, "PETSc",
          "-ksp_type cg -pc_type gamg");
    });

    block("PETSc: Neo-Hookean bar, compared with SkylineLU", [&]()
    {
      const char* model = "TotalLagrangianContinuum";

      Vector u0 = bar(model, "NeoHooke", 0.5, "SkylineLU", "");
      Vector u1 = bar(model, "NeoHooke", 0.5, "PETSc", LU);

      check("same state",
            maxAbs(Vector(u1 - u0)) / maxAbs(u0), 0.0, 1.0e-8);
    });
  });
}
