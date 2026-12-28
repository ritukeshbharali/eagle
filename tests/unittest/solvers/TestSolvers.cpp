/** @file TestSolvers.cpp
 *  @brief Unit tests of the solver and stepping modules: BFGS,
 *  AdaptiveStepping and FlexArclen.
 *
 *  The modules are run, step by step, on small problems with a known
 *  solution:
 *
 *   - BFGS: a linear elastic bar (exact in one Newton iteration) and a
 *     Neo-Hookean bar under large stretch, compared with jive's Nonlin.
 *   - AdaptiveStepping: the step sequence of each adaptivity type, the
 *     end time, the Dirichlet values that follow the increment, and the
 *     retry with a smaller step after a failed one.
 *   - FlexArclen: a homogeneous phase-field (AT2) bar under tension,
 *     whose peak stress is 3 sqrt(3) / 16 sqrt(E Gc / l).
 *
 *  Build and run (see tests/unittest/makefile):
 *    cd tests/unittest/solvers
 *    make opt
 *    ./testsolvers-opt
 *
 *  The program exits with a non-zero status if any check fails.
 *
 *  Updates (when, what and who)
 *     - [17 December 2026] Created. (RB)
 */

#include <vector>

#include <jive/app/Module.h>
#include <jive/app/ModuleFactory.h>
#include <jive/implict/SolverInfo.h>
#include <jive/util/Constraints.h>
#include <jive/util/Globdat.h>

#include "TestFixture.h"

#include "util/XNames.h"

using namespace test;

using jive::app::Module;
using jive::implict::SolverInfo;
using jive::util::Globdat;

//-----------------------------------------------------------------------
//   problems
//-----------------------------------------------------------------------

/// Bar [0, L] x [0, 1] of 2 nx Triangle3. Bottom nodes 0..nx, top nodes
/// nx+1..2nx+1. Groups: left (x = 0), right (x = L), corner (node 0).

static void bar (Fixture& fx, idx_t nx, double L)
{
  for (idx_t j = 0; j < 2; j++)
  {
    for (idx_t i = 0; i <= nx; i++)
    {
      fx.addNode({L * (double) i / (double) nx, (double) j});
    }
  }

  for (idx_t i = 0; i < nx; i++)
  {
    const idx_t a = i, b = i + 1, c = nx + 2 + i, d = nx + 1 + i;

    fx.addElem({a, b, c});
    fx.addElem({a, c, d});
  }

  fx.elemGroupAll();
  fx.nodeGroup("left",   {0, nx + 1});
  fx.nodeGroup("right",  {nx, 2 * nx + 1});
  fx.nodeGroup("corner", {0});
}

/// model = "Matrix" { model = "Multi" { bulk, cons, lodi } }: returns
/// the Multi model, with `bulk` to be filled in.

static Properties matrixModel (Fixture& fx, bool symmetric = true)
{
  Properties m = fx.props.makeProps("model");

  m.set("type", "Matrix");

  Properties mx = m.makeProps("matrix");

  mx.set("type",      "FEM");
  mx.set("symmetric", symmetric);

  Properties multi = m.makeProps("model");

  multi.set("type",   "Multi");
  multi.set("models", strings({"bulk", "cons", "lodi"}));

  Properties lodi = multi.makeProps("lodi");

  lodi.set("type",  "Lodi");
  lodi.set("group", "right");

  return multi;
}

/// Fill in the `bulk` model: type, shape and material.

static Properties continuum

  (const Properties& multi, const char* type, const char* matType)

{
  Properties b = multi.makeProps("bulk");

  b.set("type",     type);
  b.set("elements", "all");

  Properties s = b.makeProps("shape");

  s.set("type",      "Triangle3");
  s.set("intScheme", "Gauss1");

  Properties mat = b.makeProps("material");

  mat.set("type",  matType);
  mat.set("state", "PLANE_STRESS");

  if (String(matType) == "NeoHooke")
  {
    mat.set("state",  "PLANE_STRAIN");
    mat.set("lambda", 40.0);
    mat.set("mu",     40.0);
  }
  else
  {
    mat.set("young",   100.0);
    mat.set("poisson", 0.0);
  }

  return b;
}

/// Dirichlet: left ux = 0, corner uy = 0, right ux = factor * total

static void dirichlet (const Properties& multi, double factor, double step)
{
  Properties c = multi.makeProps("cons");

  c.set("type",       "Dirichlet");
  c.set("nodeGroups", strings({"left", "corner", "right"}));
  c.set("dofs",       strings({"ux",   "uy",     "ux"}));
  c.set("factors",    makeVector({0.0, 0.0, factor}));
  c.set("stepSize",   step);
}

/// Use SkylineLU as the linear solver of the module with properties p.

static void linearSolver (const Properties& p)
{
  p.makeProps("solver").set("type", "SkylineLU");
}

/// Create, configure and initialize the module in props.solver

static Ref<Module> solverModule (Fixture& fx)
{
  fx.init();

  String type;

  fx.props.getProps("solver").get(type, "type");

  Ref<Module> mod = jive::app::ModuleFactory::newInstance(
    type,
    "solver", fx.conf, fx.props, fx.globdat);

  mod->configure(fx.props, fx.globdat);
  mod->init(fx.conf, fx.props, fx.globdat);

  return mod;
}

/// A variable (`load` or `disp`) of the Lodi model, x component.

static double lodi (Fixture& fx, const char* what)
{
  Properties vars = Globdat::getVariables("model.model.lodi", fx.globdat);
  Vector     v;

  vars.get(v, what);

  return v[0];
}

/// Number of iterations of the last step; -1 if not known.

static idx_t iterCount (Fixture& fx)
{
  idx_t n = -1;

  SolverInfo::get(fx.globdat).find(n, SolverInfo::ITER_COUNT);

  return n;
}

/// The time in globdat, or another number if a key is given; -1 if not
/// found.

static double timeOf (Fixture& fx, const char* key = Globdat::TIME)
{
  double t = -1.0;

  fx.globdat.find(t, key);

  return t;
}

//-----------------------------------------------------------------------
//   main
//-----------------------------------------------------------------------

/// Run all checks; the exit status is non-zero if any check fails.

int main ()
{
  return run([]()
  {
    // -------------------------------------------------------------
    //  BFGS
    // -------------------------------------------------------------

    block("BFGS: linear problem, Newton (reformIter = 0)", [&]()
    {
      Fixture fx;

      bar(fx, 2, 1.0);

      Properties multi = matrixModel(fx);

      continuum(multi, "SmallStrainContinuum", "Hooke");
      dirichlet(multi, 1.0, 0.1);

      Properties s = fx.props.makeProps("solver");

      s.set("type",       "BFGS");
      s.set("precision",  1.0e-10);
      s.set("reformIter", 0);
      linearSolver(s);

      Ref<Module> mod = solverModule(fx);

      mod->run(fx.globdat);

      check("u right = 0.1",       lodi(fx, "disp"), 0.1);
      check("load = E eps A = 10", lodi(fx, "load"), 10.0, 1.0e-8);
      checkTrue("at most 2 iterations", iterCount(fx) <= 2);

      // u = 0.1 x everywhere (uniaxial stress, nu = 0)

      Vector u   = fx.state();
      double err = 0.0;

      for (idx_t a = 0; a < fx.nodes.size(); a++)
      {
        Vector X(2);

        fx.nodes.getNodeCoords(X, a);
        err = std::max(err, std::abs(u[fx.dof(a, "ux")] - 0.1 * X[0]));
        err = std::max(err, std::abs(u[fx.dof(a, "uy")]));
      }

      check("u = 0.1 x", err, 0.0, 1.0e-10);

      mod->run(fx.globdat);

      check("step 2: u right = 0.2", lodi(fx, "disp"), 0.2);
      check("step 2: load = 20",     lodi(fx, "load"), 20.0, 1.0e-8);
    });

    // Neo-Hookean bar stretched by 50 % in one step: the same solution
    // from BFGS (with and without matrix updates) and from Nonlin

    auto nonlinear = [](const char* type, idx_t reformIter, idx_t& iters)
    {
      Fixture fx;

      bar(fx, 3, 1.0);

      Properties multi = matrixModel(fx);

      continuum(multi, "TotalLagrangianContinuum", "NeoHooke");
      dirichlet(multi, 1.0, 0.5);

      Properties s = fx.props.makeProps("solver");

      s.set("type",      type);
      s.set("precision", 1.0e-10);
      s.set("maxIter",   100);

      if (reformIter >= 0)
      {
        s.set("reformIter", reformIter);
      }

      linearSolver(s);

      Ref<Module> mod = solverModule(fx);

      mod->run(fx.globdat);

      iters = iterCount(fx);

      return Vector(fx.state().clone());
    };

    block("BFGS: nonlinear problem, compared with Nonlin", [&]()
    {
      idx_t nNonlin, nNewton, nBFGS;

      Vector u0 = nonlinear("Nonlin", -1, nNonlin);
      Vector u1 = nonlinear("BFGS",    0, nNewton);
      Vector u2 = nonlinear("BFGS",   10, nBFGS);

      check("Newton (reformIter = 0) = Nonlin",
            maxAbs(Vector(u1 - u0)) / maxAbs(u0), 0.0, 1.0e-8);
      check("BFGS (reformIter = 10) = Nonlin",
            maxAbs(Vector(u2 - u0)) / maxAbs(u0), 0.0, 1.0e-8);
      check("Newton: same iterations as Nonlin",
            (double) nNewton, (double) nNonlin, 0.0);
      checkTrue("Nonlin needs more than 1 iteration (nonlinear)", nNonlin > 1);

      System::out() << "  iterations: Nonlin " << nNonlin
                    << ", BFGS Newton " << nNewton
                    << ", BFGS " << nBFGS << "\n";
    });

    // -------------------------------------------------------------
    //  AdaptiveStepping
    // -------------------------------------------------------------

    // A linear bar with Dirichlet right ux = 0.1 t, wrapped Nonlin

    auto stepping = [](Fixture& fx, const char* adaptivity)
    {
      bar(fx, 2, 1.0);

      Properties multi = matrixModel(fx);

      continuum(multi, "SmallStrainContinuum", "Hooke");
      dirichlet(multi, 0.1, 123.0);   // the step size is replaced

      Properties s = fx.props.makeProps("solver");

      s.set("type",       "AdaptiveStepping");
      s.set("adaptivity", adaptivity);

      Properties n = s.makeProps("solver");

      n.set("type",      "Nonlin");
      n.set("precision", 1.0e-8);
      linearSolver(n);

      return s;
    };

    // Run until EXIT; the committed times

    auto runAll = [](Fixture& fx, Ref<Module> mod, idx_t maxRuns = 100)
    {
      std::vector<double> times;

      for (idx_t i = 0; i < maxRuns; i++)
      {
        if (mod->run(fx.globdat) == Module::EXIT)
        {
          break;
        }

        bool accepted = false;

        fx.globdat.find(accepted, XProps::ACCEPTED);

        if (accepted)
        {
          times.push_back(timeOf(fx));
        }
      }

      return times;
    };

    block("AdaptiveStepping: fixed increments up to timeMax", [&]()
    {
      Fixture    fx;
      Properties s = stepping(fx, "fixed");

      s.set("startIncr", 0.3);
      s.set("timeMax",   1.0);

      Ref<Module>         mod   = solverModule(fx);
      std::vector<double> times = runAll(fx, mod);

      check("4 steps", (double) times.size(), 4.0);

      if (times.size() == 4)
      {
        check("t1", times[0], 0.3);
        check("t3", times[2], 0.9);
        check("last step shortened to timeMax", times[3], 1.0);
      }

      check("step number", (double) [&]() {
        idx_t k = -1; fx.globdat.find(k, Globdat::TIME_STEP); return k; }(), 4.0);

      // Dirichlet follows the increments: u = 0.1 t

      check("u right = 0.1 timeMax", lodi(fx, "disp"), 0.1);
      check("load", lodi(fx, "load"), 10.0, 1.0e-8);
    });

    block("AdaptiveStepping: scheduled reduction (reduce)", [&]()
    {
      Fixture    fx;
      Properties s = stepping(fx, "reduce");

      s.set("startIncr",  0.1);
      s.set("minIncr",    1.0e-3);
      s.set("reduction",  0.5);
      s.set("reduceStep", makeIdx({2}));
      s.set("timeMax",    0.4);

      Ref<Module>         mod   = solverModule(fx);
      std::vector<double> times = runAll(fx, mod);

      // 0.1, 0.2, then increments of 0.05

      check("steps", (double) times.size(), 6.0);

      if (times.size() >= 4)
      {
        check("t2", times[1], 0.2);
        check("t3 = 0.2 + 0.05", times[2], 0.25);
        check("t4", times[3], 0.30);
      }
    });

    block("AdaptiveStepping: adaptive increase for a linear problem", [&]()
    {
      Fixture    fx;
      Properties s = stepping(fx, "adaptive");

      s.set("startIncr", 0.1);
      s.set("maxIncr",   0.4);
      s.set("optIter",   5);
      s.set("timeMax",   1.0);

      Ref<Module>         mod   = solverModule(fx);
      std::vector<double> times = runAll(fx, mod);

      // n = 1 iteration: dt *= 0.5^((1 - 5)/4) = 2, up to maxIncr:
      // 0.1, 0.3 (0.2), 0.7 (0.4), 1.0 (0.4, shortened to 0.3)

      check("steps", (double) times.size(), 4.0);

      if (times.size() == 4)
      {
        check("t2 (increment doubled)", times[1], 0.3);
        check("t3 (maxIncr)",           times[2], 0.7);
        check("t4 (timeMax)",           times[3], 1.0);
      }
    });

    block("AdaptiveStepping: a failed step is retried with a smaller one", [&]()
    {
      Fixture fx;

      bar(fx, 3, 1.0);

      Properties multi = matrixModel(fx);

      continuum(multi, "TotalLagrangianContinuum", "NeoHooke");
      dirichlet(multi, 0.6, 1.0);

      Properties s = fx.props.makeProps("solver");

      s.set("type",       "AdaptiveStepping");
      s.set("adaptivity", "fixed");
      s.set("startIncr",  1.0);
      s.set("minIncr",    1.0e-3);
      s.set("reduction",  0.25);
      s.set("timeMax",    1.0);

      Properties n = s.makeProps("solver");

      n.set("type",      "Nonlin");
      n.set("precision", 1.0e-8);
      n.set("maxIter",   3);
      linearSolver(n);

      Ref<Module> mod = solverModule(fx);

      mod->run(fx.globdat);

      bool accepted = true;

      fx.globdat.find(accepted, XProps::ACCEPTED);

      checkTrue("full step (60 % stretch, 3 iterations) fails", ! accepted);
      check("time restored", timeOf(fx), 0.0);

      std::vector<double> times = runAll(fx, mod);

      checkTrue("smaller steps converge", times.size() > 1);
      check("first accepted step: 0.25", times.empty() ? -1.0 : times[0], 0.25);
      check("ends at timeMax", times.empty() ? -1.0 : times.back(), 1.0);
      check("u right = 0.6", lodi(fx, "disp"), 0.6, 1.0e-10);
    });

    // -------------------------------------------------------------
    //  FlexArclen
    // -------------------------------------------------------------

    block("FlexArclen: homogeneous AT2 bar, peak stress", [&]()
    {
      const double E = 100.0, Gc = 1.0, l = 0.25;

      Fixture fx;

      bar(fx, 4, 1.0);

      Properties multi = matrixModel(fx, false);
      Properties b     = multi.makeProps("bulk");

      b.set("type",           "PhaseFracture");
      b.set("elements",       "all");
      b.set("fractureType",   "at2");
      b.set("griffithEnergy", Gc);
      b.set("lengthScale",    l);
      b.set("keepOffDiags",   true);
      b.set("arcLenMode",     true);

      Properties sh = b.makeProps("shape");

      sh.set("type",      "Triangle3");
      sh.set("intScheme", "Gauss1");

      Properties mat = b.makeProps("material");

      // with nu = 0, plane strain is uniaxial stress too

      mat.set("type",    "AmorPhase");
      mat.set("state",   "PLANE_STRAIN");
      mat.set("young",   E);
      mat.set("poisson", 0.0);

      Properties c = multi.makeProps("cons");

      c.set("type",        "DispArclen");
      c.set("dispIncr",    1.0e-2);
      c.set("minDispIncr", 1.0e-4);
      c.set("optIter",     5);
      c.set("minIncr",     1.0e-5);
      c.set("maxIncr",     2.0e-2);
      c.set("swtEnergy",   2.0e-2);
      c.set("swtIter",     10);

      Properties bc = c.makeProps("constraints");

      bc.set("nodeGroups", strings({"left", "corner", "right"}));
      bc.set("dofs",       strings({"ux",   "uy",     "ux"}));
      bc.set("loaded",     2);

      Properties s = fx.props.makeProps("solver");

      s.set("type", "FlexArclen");

      Properties nl = s.makeProps("nonLin");

      nl.set("precision", 1.0e-6);
      nl.set("maxIter",   20);
      nl.set("bounds",    strings({"b1"}));
      linearSolver(nl);

      Properties b1 = nl.makeProps("b1");

      b1.set("dofType",    "phi");
      b1.set("lowerBound", 0.0);
      b1.set("upperBound", 1.0);

      Properties al = s.makeProps("arcLen");

      al.set("precision", 1.0e-6);
      al.set("maxIter",   50);
      al.set("deltaCons", false);
      // no `model`: the arc-length function comes from the main model
      // (`model = none` in a .pro file)
      linearSolver(al);

      Ref<Module> mod = solverModule(fx);

      double peak = 0.0, upeak = 0.0, last = 0.0, ulast = 0.0;
      idx_t  nacc = 0, narc = 0;

      Ref<jive::util::Constraints> cons =
        jive::util::Constraints::get(fx.dofs, fx.globdat);

      for (idx_t i = 0; i < 200 && ulast < 0.4; i++)
      {
        if (mod->run(fx.globdat) == Module::EXIT)
        {
          break;
        }

        bool accepted = false;

        fx.globdat.find(accepted, XProps::ACCEPTED);

        if (! accepted)
        {
          continue;
        }

        nacc++;

        // under arc-length control the loaded dof is not prescribed

        if (! cons->isSlaveDof(fx.dof(4, "ux")))
        {
          narc++;
        }

        last  = lodi(fx, "load");
        ulast = lodi(fx, "disp");

        if (last > peak)
        {
          peak  = last;
          upeak = ulast;
        }
      }

      // sigma = (1 - phi)^2 E eps, phi = E eps^2 / (Gc/l + E eps^2):
      // maximum at E eps^2 = Gc / (3 l)

      const double sc = 3.0 * std::sqrt(3.0) / 16.0 * std::sqrt(E * Gc / l);
      const double ec = std::sqrt(Gc / (3.0 * l * E));

      check("peak stress = 3 sqrt(3)/16 sqrt(E Gc / l)", peak, sc, 1.0e-2);
      check("strain at the peak", upeak, ec, 0.1);

      // after the peak, the homogeneous softening branch

      const double a   = Gc / l;
      const double sig = a * a * E * ulast / std::pow(a + E * ulast * ulast, 2);

      checkTrue("past the peak", ulast > 2.0 * ec);
      check("post-peak stress on the softening curve", last, sig, 2.0e-2);

      Properties diss("params");
      double     d = -1.0;

      fx.model->takeAction("GET_DISSIPATION", diss, fx.globdat);
      diss.find(d, "cons");

      // energy balance of the homogeneous bar: the dissipated energy
      // is the crack energy Gc / (2 l) phi^2 V (V = 1)

      const double phi = E * ulast * ulast / (a + E * ulast * ulast);

      check("dissipation = Gc / (2 l) phi^2", d, 0.5 * a * phi * phi, 3.0e-2);
      checkTrue("switched to arc-length control", narc > 0);

      System::out() << "  " << nacc << " steps (" << narc
                    << " arc-length), u = " << ulast << ", peak " << peak
                    << " at u = " << upeak << ", dissipation " << d << "\n";
    });
  });
}
