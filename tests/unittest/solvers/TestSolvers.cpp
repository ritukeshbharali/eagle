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
 *     whose peak stress is 3 sqrt(3) / 16 sqrt(E Gc / l); and the end of
 *     the retries if every solve fails, with DispArclen and with
 *     ConstLoadArclen.
 *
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

#include <algorithm>
#include <vector>

#include <jive/app/Module.h>
#include <jive/app/ModuleFactory.h>
#include <jive/implict/ArclenActions.h>
#include <jive/implict/SolverInfo.h>
#include <jive/model/Model.h>
#include <jive/model/ModelFactory.h>
#include <jive/model/StateVector.h>
#include <jive/util/Constraints.h>
#include <jive/util/Globdat.h>

#include "TestFixture.h"

#include "constraints/ConstLoadArclenModel.h"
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

/// Phase-field (AT2) model with a DispArclen model that pulls at the right
/// end, and a FlexArclen solver with the given precision and numbers of
/// iterations (displacement and arc-length control).

static void flexArclen

  (Fixture& fx, double E, double Gc, double l,
   double precision, int nlIter, int alIter)

{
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

  nl.set("precision", precision);
  nl.set("maxIter",   nlIter);
  nl.set("bounds",    strings({"b1"}));
  linearSolver(nl);

  Properties b1 = nl.makeProps("b1");

  b1.set("dofType",    "phi");
  b1.set("lowerBound", 0.0);
  b1.set("upperBound", 1.0);

  Properties al = s.makeProps("arcLen");

  al.set("precision", precision);
  al.set("maxIter",   alIter);
  al.set("deltaCons", false);
  // no `model`: the arc-length function comes from the main model
  // (`model = none` in a .pro file)
  linearSolver(al);
}

/// A porous bar under its own weight, with FlexArclen and ConstLoadArclen.
/// The precision can not be reached, so that every solve fails.

static void porousBar (Fixture& fx)
{
  bar(fx, 4, 1.0);

  Properties multi = matrixModel(fx, false);
  Properties b     = multi.makeProps("bulk");

  multi.set("models", strings({"bulk", "bc", "cons"}));

  b.set("type",           "SaturatedPorousFracture");
  b.set("elements",       "all");
  b.set("fractureType",   "at2");
  b.set("griffithEnergy", 1.0);
  b.set("lengthScale",    0.25);
  b.set("permType",       "fixedIsoPerm");
  b.set("dtime",          1.0e-3);
  b.set("gravity",        true);
  b.set("keepOffDiags",   true);
  b.set("arcLenMode",     true);

  Properties sh = b.makeProps("shape");

  sh.set("type",      "Triangle3");
  sh.set("intScheme", "Gauss1");

  Properties mat = b.makeProps("material");

  mat.set("type",    "AmorPhase");
  mat.set("state",   "PLANE_STRAIN");
  mat.set("young",   1.0e9);
  mat.set("poisson", 0.2);

  Properties d = multi.makeProps("bc");

  d.set("type",       "Dirichlet");
  d.set("nodeGroups", strings({"left", "left", "right"}));
  d.set("dofs",       strings({"ux",   "uy",   "p"}));
  d.set("factors",    makeVector({0.0, 0.0, 0.0}));
  d.set("stepSize",   1.0);

  Properties c = multi.makeProps("cons");

  c.set("type",    "ConstLoadArclen");
  c.set("minIncr", 1.0e-4);
  c.set("maxIncr", 0.1);

  Properties s = fx.props.makeProps("solver");

  s.set("type",          "FlexArclen");
  s.set("timeStepBased", true);

  for (const char* name : { "nonLin", "arcLen", "tsArcLen" })
  {
    Properties p = s.makeProps(name);

    p.set("precision", 1.0e-30);
    p.set("maxIter",   3);
    linearSolver(p);
  }

  s.getProps("tsArcLen").set("loadScale", 1.0e-3);
  s.getProps("tsArcLen").set("deltaCons", false);
}

/// Stores the iteration numbers that the models get with GET_UNIT_LOAD.

class IterRecorder : public jive::model::Model
{
 public:

  explicit IterRecorder (const String& name) : Model(name) {}

  static Ref<Model> makeNew

    (const String& name, const Properties&, const Properties&,
     const Properties&)

  {
    return jem::newInstance<IterRecorder>(name);
  }

  virtual bool takeAction

    (const String& action, const Properties& params,
     const Properties& globdat) override

  {
    if (action == jive::implict::ArclenActions::GET_UNIT_LOAD)
    {
      idx_t inGlobdat = -1;
      idx_t inParams  = -1;

      globdat.find(inGlobdat, "iiter");
      params .find(inParams,  jive::implict::ArclenParams::IITER);

      stored.push_back(inGlobdat);
      solver.push_back(inParams);
    }

    return false;
  }

  static std::vector<idx_t> stored;  ///< globdat "iiter"
  static std::vector<idx_t> solver;  ///< Number of the solver itself
};

std::vector<idx_t> IterRecorder::stored;
std::vector<idx_t> IterRecorder::solver;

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

    block("AdaptiveStepping: a step is retried after a material error", [&]()
    {
      // The first step is so large that the return mapping fails. The
      // element is small, so that the stresses overflow before the forces.

      const double h = 1.0e-6;

      Fixture fx;

      fx.addNode({0.0, 0.0});
      fx.addNode({h,   0.0});
      fx.addNode({0.0, h  });
      fx.addNode({h,   h  });
      fx.addElem({0, 1, 3});
      fx.addElem({0, 3, 2});
      fx.elemGroupAll();
      fx.nodeGroup("left",   {0, 2});
      fx.nodeGroup("right",  {1, 3});
      fx.nodeGroup("corner", {0});

      Properties multi = matrixModel(fx);
      Properties mat   = continuum(multi, "SmallStrainContinuum", "MISO")
                           .getProps("material");

      mat.set("state",      "PLANE_STRAIN");
      mat.set("curveTemps", makeVector({0.0, 400.0}));

      for (const char* name : { "curve0", "curve1" })
      {
        Properties c = mat.makeProps(name);

        c.set("strain", makeVector({0.0, 1.0}));
        c.set("stress", makeVector({1.0, 11.0}));
      }

      dirichlet(multi, 1.0e147, 1.0);

      Properties s = fx.props.makeProps("solver");

      s.set("type",       "AdaptiveStepping");
      s.set("adaptivity", "fixed");
      s.set("startIncr",  1.0);
      s.set("minIncr",    1.0e-160);
      s.set("reduction",  1.0e-154);
      s.set("timeMax",    1.0);

      Properties n = s.makeProps("solver");

      n.set("type",      "Nonlin");
      n.set("precision", 1.0e-8);
      n.set("maxIter",   30);
      linearSolver(n);

      Ref<Module> mod = solverModule(fx);

      mod->run(fx.globdat);

      bool accepted = true;

      fx.globdat.find(accepted, XProps::ACCEPTED);
      checkTrue("first step fails", ! accepted);

      mod->run(fx.globdat);

      fx.globdat.find(accepted, XProps::ACCEPTED);
      checkTrue("smaller step accepted", accepted);
      check("strain", lodi(fx, "disp") / h, 0.1, 1.0e-8);
    });

    block("AdaptiveStepping: an inverted bar is not a solution", [&]()
    {
      // The right end is pushed through the left end. The steps are reduced
      // until the end of the bar can not move any further. All uy are zero:
      // else the bar can pass by rotating 180 degrees, which is allowed.

      Fixture fx;

      bar(fx, 3, 1.0);
      fx.nodeGroup("nodes", {0, 1, 2, 3, 4, 5, 6, 7});

      Properties multi = matrixModel(fx);

      continuum(multi, "TotalLagrangianContinuum", "NeoHooke");
      dirichlet(multi, -1.5, 1.0);
      multi.getProps("cons").set("nodeGroups",
                                 strings({"left", "nodes", "right"}));

      Properties s = fx.props.makeProps("solver");

      s.set("type",       "AdaptiveStepping");
      s.set("adaptivity", "reduce");
      s.set("startIncr",  1.0);
      s.set("minIncr",    1.0e-2);
      s.set("reduction",  0.5);
      s.set("timeMax",    1.0);

      Properties n = s.makeProps("solver");

      n.set("type",      "Nonlin");
      n.set("precision", 1.0e-8);
      n.set("maxIter",   30);
      linearSolver(n);

      Ref<Module> mod = solverModule(fx);

      double umin = 0.0;
      idx_t  nacc = 0;

      for (idx_t i = 0; i < 200; i++)
      {
        Module::Status status = Module::EXIT;

        try
        {
          status = mod->run(fx.globdat);
        }
        catch (const jem::Exception&)
        {}   // no smaller step possible

        bool accepted = false;

        fx.globdat.find(accepted, XProps::ACCEPTED);

        if (accepted)
        {
          nacc++;
          umin = std::min(umin, lodi(fx, "disp"));
        }

        if (status == Module::EXIT)
        {
          break;
        }
      }

      checkTrue("some steps accepted", nacc > 0);
      checkTrue("compressed by more than 50 %", umin < -0.5);
      checkTrue("not turned inside out", umin > -1.0);

      System::out() << "  " << nacc << " steps, u = " << umin << "\n";
    });

    // -------------------------------------------------------------
    //  FlexArclen
    // -------------------------------------------------------------

    block("FlexArclen: homogeneous AT2 bar, peak stress", [&]()
    {
      const double E = 100.0, Gc = 1.0, l = 0.25;

      Fixture fx;

      bar(fx, 4, 1.0);

      flexArclen(fx, E, Gc, l, 1.0e-6, 20, 50);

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

    block("FlexArclen: two PhaseFracture models give the same as one", [&]()
    {
      std::vector<double> u[2], f[2];
      idx_t               narc = 0;

      for (int two = 0; two < 2; two++)
      {
        Fixture fx;

        bar(fx, 4, 1.0);
        flexArclen(fx, 100.0, 1.0, 0.25, 1.0e-6, 20, 50);
        fx.props.getProps("model.model.cons").set("swtEnergy", 5.0e-3);

        if (two)
        {
          Properties multi = fx.props.getProps("model.model");
          Properties b     = multi.getProps("bulk");

          multi.set("models", strings({"bulk", "bulk2", "cons", "lodi"}));
          multi.makeProps("bulk2").mergeWith(b.clone());
          b.set("elements", "half1");
          multi.getProps("bulk2").set("elements", "half2");

          fx.elemGroup("half1", makeIdx({0, 1, 2, 3}));
          fx.elemGroup("half2", makeIdx({4, 5, 6, 7}));
        }

        Ref<Module> mod = solverModule(fx);

        Ref<jive::util::Constraints> cons =
          jive::util::Constraints::get(fx.dofs, fx.globdat);

        for (idx_t i = 0; i < 40; i++)
        {
          // under arc-length control the loaded dof is not prescribed

          narc += (two && ! cons->isSlaveDof(fx.dof(4, "ux")));

          if (mod->run(fx.globdat) == Module::EXIT)
          {
            break;
          }

          u[two].push_back(lodi(fx, "disp"));
          f[two].push_back(lodi(fx, "load"));
        }
      }

      double err = 0.0;

      for (std::size_t i = 0; i < std::min(u[0].size(), u[1].size()); i++)
      {
        err = std::max(err, std::abs(u[1][i] - u[0][i]) / 0.1);
        err = std::max(err, std::abs(f[1][i] - f[0][i]) / 6.0);
      }

      check("number of steps", (double) u[1].size(), (double) u[0].size());
      check("displacement and load", err, 0.0, 1.0e-6);
      checkTrue("arc-length steps", narc > 10);
    });

    block("FlexArclen: dissipation after a switch back (preferDisp)", [&]()
    {
      const double E = 100.0, Gc = 1.0, l = 0.25;

      Fixture fx;

      bar(fx, 4, 1.0);
      flexArclen(fx, E, Gc, l, 1.0e-6, 20, 50);

      Properties c = fx.props.getProps("model.model.cons");

      c.set("preferDisp", true);
      c.set("swtEnergy",  5.0e-3);
      c.set("dispIncr",   2.0e-3);

      Ref<Module> mod = solverModule(fx);

      Ref<jive::util::Constraints> cons =
        jive::util::Constraints::get(fx.dofs, fx.globdat);

      idx_t  narc  = 0;
      idx_t  nback = 0;
      double u     = 0.0;
      double err   = 0.0;

      for (idx_t i = 0; i < 400 && u < 0.11; i++)
      {
        // under arc-length control the loaded dof is not prescribed

        const bool arc = ! cons->isSlaveDof(fx.dof(4, "ux"));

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

        narc  += arc;
        nback += (! arc && narc > 0);
        u      = lodi(fx, "disp");

        // total dissipation: the crack energy of the homogeneous bar

        const double phi = E * u * u / (Gc / l + E * u * u);

        Properties diss("params");
        double     d = -1.0;

        fx.model->takeAction("GET_DISSIPATION", diss, fx.globdat);
        diss.find(d, "cons");

        err = std::max(err, std::abs(d - 0.5 * Gc / l * phi * phi));
      }

      const double phi = E * u * u / (Gc / l + E * u * u);
      const double tot = 0.5 * Gc / l * phi * phi;

      check("largest error of the dissipation / total", err / tot, 0.0, 3.0e-2);
      checkTrue("arc-length steps", narc > 0);
      checkTrue("displacement steps after them", nback > 2);

      System::out() << "  " << narc << " arc-length steps, " << nback
                    << " displacement steps after the first, u = " << u
                    << ", dissipation " << tot << "\n";
    });

    block("FlexArclen: stops if no step size gives a solution", [&]()
    {
      // The precision can not be reached, so that every solve fails. The
      // energy increment is then increased from the largest one tried. It
      // must not become zero: the old state solves such a step, and it
      // would be accepted.

      Fixture fx;

      bar(fx, 4, 1.0);
      flexArclen(fx, 100.0, 1.0, 0.25, 1.0e-30, 4, 4);

      Ref<Module> mod = solverModule(fx);

      bool   stopped  = false;
      idx_t  nacc     = 0;
      idx_t  nincr    = 0;
      double minSize  = 1.0e10;
      double maxSize  = 0.0;
      double lastSize = 0.0;

      for (idx_t i = 0; i < 100 && ! stopped; i++)
      {
        stopped = (mod->run(fx.globdat) == Module::EXIT);

        bool accepted = false;

        fx.globdat.find(accepted, XProps::ACCEPTED);

        // the first step has no load, and does converge

        nacc += (accepted && i > 0);

        // increment (displacement or energy) of the next attempt

        Properties params("params");
        double     size = -1.0;

        fx.model->takeAction(XActions::GET_STEP_SIZE, params, fx.globdat);
        params.find(size, XProps::STEP_SIZE);

        minSize  = std::min(minSize, size);
        maxSize  = std::max(maxSize, size);
        nincr   += (i > 0 && size > lastSize);
        lastSize = size;
      }

      checkTrue("the solver gives up", stopped);
      check("steps accepted after the first", (double) nacc, 0.0);
      checkTrue("larger increments tried",   nincr > 1);
      checkTrue("all increments above zero", minSize > 0.0);
      check("largest increment is maxIncr",  maxSize, 2.0e-2);
    });

    // -------------------------------------------------------------
    //  FlexArclen with ConstLoadArclen
    // -------------------------------------------------------------

    block("ConstLoadArclen: bounds of the path parameter in retries", [&]()
    {
      const double minIncr = 1.0e-4, maxIncr = 0.1, red = 0.5;

      Properties globdat("globdat"), props("props");
      Properties c = props.makeProps("cons");

      c.set("minIncr",   minIncr);
      c.set("maxIncr",   maxIncr);
      c.set("reduction", red);
      c.set("swtEnergy", 1.0e-3);

      auto newModel = [&]()
      {
        Ref<Model> m = jem::newInstance<ConstLoadArclenModel>("cons");

        m->configure(props, globdat);

        return m;
      };

      // The path parameter: minus the arc-length function if no energy is
      // dissipated. Reading it is what a solver does in an attempt.

      auto attempt = [&](Model& m)
      {
        Properties params("params");
        double     f = 0.0;

        globdat.set(XProps::FE_DISSIPATION, 0.0);
        m.takeAction(jive::implict::ArclenActions::GET_ARC_FUNC,
                     params, globdat);
        params.get(f, jive::implict::ArclenParams::ARC_FUNC);

        return -f;
      };

      auto adapt = [&](Model& m, const char* how)
      {
        Properties params("params");
        bool       done = false;

        params.set(XProps::ADAPT_HOW,  how);
        params.set(XProps::ADAPT_FROM, 0.0);
        m.takeAction(XActions::ADAPT_STEP, params, globdat);
        params.find(done, XActions::DONE);

        return done;
      };

      // A step dissipates 0.01: switch to arc-length control

      Ref<Model> m = newModel();
      Properties params("params");

      globdat.set(Globdat::TIME_STEP,     (idx_t) 2);
      globdat.set(XProps::FE_DISSIPATION, 0.01);
      globdat.set(XProps::ACCEPTED,       true);
      params .set(SolverInfo::ITER_COUNT, (idx_t) 3);

      m->takeAction(XActions::CHECK_COMMIT, params, globdat);
      m->takeAction(XActions::TO_ARCLEN,    params, globdat);

      check("start", attempt(*m), 0.01);

      globdat.set(XProps::ACCEPTED, false);

      idx_t  n   = 0;
      double low = 1.0;

      while (n < 50 && adapt(*m, "reduce"))
      {
        low = std::min(low, attempt(*m));
        n++;
      }

      check("reductions from 0.01 to 1e-4", (double) n, 7.0);
      check("smallest value is minIncr", low, minIncr);

      // Larger values start from the largest one tried

      checkTrue("increase possible", adapt(*m, "increase"));
      check("first increase", attempt(*m), 0.01 / red);

      double high = 0.0;

      for (n = 1; n < 50 && adapt(*m, "increase"); n++)
      {
        high = std::max(high, attempt(*m));
      }

      check("increases from 0.01 to 0.1", (double) n, 4.0);
      check("largest value is maxIncr", high, maxIncr);

      // The first step fails: there is no dissipation to start from

      m = newModel();

      m->takeAction(XActions::TO_ARCLEN, params, globdat);

      check("start after a failed first step", attempt(*m), minIncr);
    });

    block("TSArclen: iteration number for the unit load", [&]()
    {
      // SaturatedPorousFracture takes another reference state in the first
      // iteration (globdat "iiter" = 0) than in the next ones

      jive::model::ModelFactory::declare("IterRecorder",
                                         &IterRecorder::makeNew);

      Fixture fx;

      porousBar(fx);

      Properties multi = fx.props.getProps("model.model");

      multi.set("models", strings({"bulk", "bc", "cons", "iter"}));
      multi.makeProps("iter").set("type", "IterRecorder");

      Ref<Module> mod = solverModule(fx);

      // Start in the middle of a run: the last two states are different, so
      // that the unit load is not zero in the first iteration

      for (idx_t a = 0; a < fx.nodes.size(); a++)
      {
        Vector x(2);

        fx.nodes.getNodeCoords(x, a);

        fx.state()[fx.dof(a, "ux")] = 1.0e-5 * x[0];
        fx.state()[fx.dof(a, "p")]  = 1.0e3 * (1.0 - x[0]);
      }

      jive::model::StateVector::updateOld(fx.dofs, fx.globdat);

      IterRecorder::stored.clear();
      IterRecorder::solver.clear();

      for (int i = 0; i < 4; i++)
      {
        mod->run(fx.globdat);
      }

      const std::vector<idx_t>& it = IterRecorder::solver;

      checkTrue("starts at 0", ! it.empty() && it[0] == 0);
      checkTrue("more iterations", std::count(it.begin(), it.end(), 2) > 0);
      checkTrue("a new solve starts at 0 again",
                std::count(it.begin(), it.end(), 0) > 1);
      checkTrue("globdat has the number of the solver",
                IterRecorder::stored == it);

      System::out() << "  " << (idx_t) it.size() << " unit loads\n";
    });

    block("FlexArclen: stops, with ConstLoadArclen", [&]()
    {
      Fixture fx;

      porousBar(fx);

      Ref<Module> mod = solverModule(fx);

      bool   stopped = false;
      idx_t  nacc    = 0;
      idx_t  nrun    = 0;

      while (nrun < 100 && ! stopped)
      {
        stopped = (mod->run(fx.globdat) == Module::EXIT);
        nrun++;

        bool accepted = false;

        fx.globdat.find(accepted, XProps::ACCEPTED);

        nacc += accepted;
      }

      checkTrue("the solver gives up", stopped);
      check("accepted steps", (double) nacc, 0.0);
      check("time restored", timeOf(fx), 0.0);

      System::out() << "  " << nrun << " attempts\n";
    });
  });
}
