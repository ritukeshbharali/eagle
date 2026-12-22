/** @file TestAccelerate.cpp
 *  @brief Unit tests of the Apple Accelerate solver (AppleAccelerateSolver).
 *
 *   - Small systems of equations with a known solution, or compared
 *     with jive's SparseLU: all factorizations, orderings and options,
 *     constraints, new matrix values and structure, and errors.
 *   - An elastic and a Neo-Hookean bar, solved by Nonlin with Accelerate.
 *
 *  Needs macOS 15.5 or later. Build and run:
 *    cd tests/unittest
 *    make test accelerate
 *
 *  The program exits with a non-zero status if any check fails.
 *
 *  Updates (when, what and who)
 *     - [22 December 2026] Created. (RB)
 */

#include <string>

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

#include "solvers/linear/AppleAccelerateSolver.h"

using namespace test;

using jem::newInstance;
using jive::algebra::FlexMatrixBuilder;
using jive::algebra::StdVectorSpace;
using jive::app::Module;
using jive::solver::AppleAccelerateSolver;
using jive::solver::Solver;
using jive::solver::SolverFactory;
using jive::solver::SolverInfo;
using jive::solver::SolverParams;
using jive::util::Constraints;
using jive::util::Globdat;
using jive::util::XDofSpace;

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

  /// A solver with the given type and, for AppleAccelerate, factorization. The
  /// properties in `extra` are added to those of the solver.

  Ref<Solver> solver

    (const char* type, const char* factorization = "LU", bool constrained = false,
     const Properties& extra = Properties())

  {
    Properties conf ("conf");
    Properties props("props");
    Properties p = props.makeProps("solver");

    p.set("type",      type);
    p.set("precision", 1.0e-10);

    if (String(type) == "AppleAccelerate")
    {
      p.set("factorization", factorization);
      p.mergeWith(extra);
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
   const char* solverType, const char* factorization)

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

  if (String(solverType) == "AppleAccelerate")
  {
    l.set("precision",     1.0e-11);
    l.set("factorization", factorization);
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

//-----------------------------------------------------------------------
//   main
//-----------------------------------------------------------------------

/// Run all checks; the exit status is non-zero if any check fails.

int main ()
{
  return run([]()
  {
    const char* type = "AppleAccelerate";

    jive::solver::declareSolvers();
    AppleAccelerateSolver::declare();

    block("Accelerate: symmetric matrix, all factorizations", [&]()
    {
      Chain chain(20);

      chain.fill(0.1, 0.0);

      for (const char* f : {"LU", "Cholesky", "LDLT", "QR"})
      {
        check(f, chain.error(chain.solver(type, f)), 0.0);
      }
    });

    block("Accelerate: non-symmetric matrix", [&]()
    {
      Chain chain(20);

      chain.fill(0.1, 0.5);

      check("LU", chain.error(chain.solver(type, "LU")), 0.0);
      check("QR", chain.error(chain.solver(type, "QR")), 0.0);
    });

    // 2 + d = 0.5: eigenvalues of both signs

    block("Accelerate: symmetric indefinite matrix", [&]()
    {
      Chain chain(20);

      chain.fill(-1.5, 0.0);

      check("LDLT", chain.error(chain.solver(type, "LDLT")), 0.0);
      check("LU",   chain.error(chain.solver(type, "LU")),   0.0);

      Ref<Solver> s = chain.solver(type, "Cholesky");

      checkTrue("Cholesky: throws", throws([&]() { chain.error(s); }));

      // The same solver can be used again with a good matrix

      chain.fill(0.1, 0.0);
      check("Cholesky, after the error", chain.error(s), 0.0);
    });

    // Row and column 3 are zero, but the right-hand side is not

    block("Accelerate: singular matrix", [&]()
    {
      Chain chain(10);

      chain.fill(0.1, 0.0);

      for (idx_t i = 2; i <= 4; i++)
      {
        chain.mb->setValue(3, i, 0.0);
        chain.mb->setValue(i, 3, 0.0);
      }

      chain.mb->updateMatrix();

      for (const char* f : {"LU", "Cholesky", "LDLT", "QR"})
      {
        checkTrue(std::string(f) + ": throws", throws([&]()
        {
          Vector u(chain.n);

          u = 0.0;
          chain.solver(type, f)->solve(u, chain.exact());
        }));
      }
    });

    block("Accelerate: orderings and scaling", [&]()
    {
      Chain chain(200);

      for (const char* f : {"LU", "Cholesky", "LDLT", "QR"})
      {
        const bool nonsym = (f[1] == 'U' || f[0] == 'Q');

        chain.fill(0.1, nonsym ? 0.5 : 0.0);

        for (const char* ordering : {"default", "amd", "metis"})
        {
          Properties p("extra");

          p.set("matrixOrdering", ordering);
          p.set("matrixScaling",  true);
          p.set("pivotTolerance", 0.1);

          check(std::string(f) + ", " + ordering,
                chain.error(chain.solver(type, f, false, p)), 0.0);
        }
      }
    });

    // u0 = 0.5, u7 = 2 u3 + 0.1, u9 = u4 - u5: compared with SparseLU

    block("Accelerate: prescribed values and master-slave constraints", [&]()
    {
      for (const char* f : {"LU", "Cholesky", "LDLT", "QR"})
      {
        const bool nonsym = (f[1] == 'U' || f[0] == 'Q');

        Chain chain(12);

        chain.fill(0.2, nonsym ? 0.3 : 0.0);

        chain.cons->addConstraint(0, 0.5);
        chain.cons->addConstraint(7, 0.1, 3, 2.0);
        chain.cons->addConstraint(9, makeIdx({4, 5}), makeVector({1.0, -1.0}));
        chain.cons->compress();

        Vector b = chain.exact();
        Vector u(chain.n), v(chain.n);

        u = 0.0;
        v = 0.0;

        chain.solver("SparseLU", "", true)->solve(v, b);
        chain.solver(type,       f,  true)->solve(u, b);

        check(std::string(f) + ": same as SparseLU",
              maxAbs(Vector(u - v)) / maxAbs(v), 0.0);
        check("u0", u[0], 0.5);
        check("u7 = 2 u3 + 0.1", u[7], 2.0 * u[3] + 0.1);
        check("u9 = u4 - u5",    u[9], u[4] - u[5]);
      }
    });

    // One solver, used again after the matrix has changed

    block("Accelerate: new matrix values and a new structure", [&]()
    {
      Chain chain(10);

      chain.fill(0.1, 0.0);

      Ref<Solver> s = chain.solver(type);

      check("first solve", chain.error(s), 0.0);
      check("same matrix", chain.error(s), 0.0);

      chain.fill(3.0, 0.4);
      check("new values", chain.error(s), 0.0);
      check("one iteration: the LU is up to date",
            (double) iterCount(s), 1.0);

      chain.mb->setValue(0, chain.n - 1, 0.7);
      chain.mb->updateMatrix();
      check("new structure", chain.error(s), 0.0);
      check("one iteration: the LU is up to date",
            (double) iterCount(s), 1.0);
    });

    block("Accelerate: properties", [&]()
    {
      Chain      chain(10);
      Properties p("extra"), bad("bad"), conf("conf");
      String     factorization, ordering;

      chain.fill(0.1, 0.0);
      p  .set("matrixOrdering", "metis");
      bad.set("matrixOrdering", "unknown");

      Ref<Solver> s = chain.solver(type, "LDLT", false, p);

      s->getConfig(conf);
      conf.getProps("solver").get(factorization, "factorization");
      conf.getProps("solver").get(ordering,      "matrixOrdering");

      checkTrue("factorization",  factorization == "LDLT");
      checkTrue("matrixOrdering", ordering      == "metis");

      // The output of getConfig is valid input

      check("before configure(getConfig())", chain.error(s), 0.0);
      s->configure(conf);
      check("after configure(getConfig())", chain.error(s), 0.0);

      checkTrue("unknown ordering: throws", throws([&]()
      {
        chain.solver(type, "LU", false, bad);
      }));
      checkTrue("unknown factorization: throws", throws([&]()
      {
        chain.solver(type, "unknown");
      }));
    });

    block("Accelerate: elastic bar with Nonlin", [&]()
    {
      bar("SmallStrainContinuum", "Hooke", 0.1, type, "LU");
      bar("SmallStrainContinuum", "Hooke", 0.1, type, "Cholesky");
    });

    block("Accelerate: Neo-Hookean bar, compared with SkylineLU", [&]()
    {
      const char* model = "TotalLagrangianContinuum";

      Vector u0 = bar(model, "NeoHooke", 0.5, "SkylineLU", "");
      Vector u1 = bar(model, "NeoHooke", 0.5, type,        "LDLT");

      check("same state",
            maxAbs(Vector(u1 - u0)) / maxAbs(u0), 0.0, 1.0e-8);
    });
  });
}
