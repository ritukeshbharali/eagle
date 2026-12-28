/** @file TestIO.cpp
 *  @brief Unit tests of the input/output classes: the Lodi model
 *  (load-displacement data) and the Paraview module (VTK output).
 *
 *  An elastic SmallStrainContinuum model on a unit square is given a
 *  homogeneous displacement u_x = 0.1 x, for which the load and the
 *  stress are known (E = 100, nu = 0: sigma_xx = 10). The Lodi
 *  variables and file, and the .vtu/.pvd files of the Paraview module,
 *  are checked against these values. Files are written to a temporary
 *  directory that is removed at the end.
 *
 *  Build and run (see tests/unittest/makefile):
 *    cd tests/unittest/io
 *    make opt
 *    ./testio-opt
 *
 *  The program exits with a non-zero status if any check fails.
 *
 *  Updates (when, what and who)
 *     - [17 December 2026] Created. (RB)
 */

#include <fstream>
#include <sstream>

#include <cstdlib>

#include <dirent.h>
#include <unistd.h>

#include <jive/app/Module.h>
#include <jive/app/ModuleFactory.h>
#include <jive/util/Globdat.h>

#include "TestFixture.h"

#include "util/XNames.h"

using namespace test;


using jive::app::Module;
using jive::model::Actions;
using jive::util::Globdat;

//-----------------------------------------------------------------------
//   helpers
//-----------------------------------------------------------------------

/// Unit square of two Triangle3, nodes 0 (0,0), 1 (1,0), 2 (1,1),
/// 3 (0,1); group right = {1, 2}. Model: Multi of an elastic bulk model
/// and `extra` (returned to be filled in, or unused when type is null).

static Properties setup (Fixture& fx, const char* type)
{
  fx.addNode({0.0, 0.0});
  fx.addNode({1.0, 0.0});
  fx.addNode({1.0, 1.0});
  fx.addNode({0.0, 1.0});

  fx.addElem({0, 1, 2});
  fx.addElem({0, 2, 3});

  fx.elemGroupAll();
  fx.nodeGroup("right", {1, 2});

  Properties m = fx.props.makeProps("model");

  m.set("type",   "Multi");
  m.set("models", type ? strings({"bulk", "extra"}) : strings({"bulk"}));

  Properties b = m.makeProps("bulk");

  b.set("type",     "SmallStrainContinuum");
  b.set("elements", "all");

  Properties s = b.makeProps("shape");

  s.set("type",      "Triangle3");
  s.set("intScheme", "Gauss1");

  Properties mat = b.makeProps("material");

  mat.set("type",    "Hooke");
  mat.set("young",   100.0);
  mat.set("poisson", 0.0);
  mat.set("state",   "PLANE_STRESS");

  Properties e = m.makeProps("extra");

  if (type)
  {
    e.set("type", type);
  }

  return e;
}

/// u_x = a x, u_y = 0

static void stretch (Fixture& fx, double a)
{
  Vector u = fx.state();

  u = 0.0;

  for (idx_t i = 0; i < 4; i++)
  {
    Vector X(2);

    fx.nodes.getNodeCoords(X, i);
    u[fx.dof(i, "ux")] = a * X[0];
  }
}

/// A variable (e.g. "load") of the Lodi model `extra`.

static Vector lodiVar (Fixture& fx, const char* name)
{
  Properties vars = Globdat::getVariables("model.extra", fx.globdat);
  Vector     v;

  vars.get(v, name);

  return v;
}

/// The contents of a file.

static std::string readFile (const std::string& p)
{
  std::ifstream     in(p);
  std::stringstream ss;

  ss << in.rdbuf();

  return ss.str();
}

/// Whether a file exists.

static bool exists (const std::string& p)
{
  return std::ifstream(p).good();
}

/// Number of times that `what` occurs in a text.

static idx_t countOf (const std::string& text, const std::string& what)
{
  idx_t  n   = 0;
  size_t pos = 0;

  while ((pos = text.find(what, pos)) != std::string::npos)
  {
    n++;
    pos += what.size();
  }

  return n;
}

/// The numbers in the DataArray named `name` of a .vtu file

static std::vector<double> dataArray

  (const std::string& text, const std::string& name)

{
  std::vector<double> values;

  size_t pos = text.find("Name=\"" + name + "\"");

  if (pos == std::string::npos)
  {
    return values;
  }

  pos = text.find('>', pos) + 1;

  const size_t end = text.find("</DataArray>", pos);

  std::istringstream in(text.substr(pos, end - pos));
  double             v;

  while (in >> v)
  {
    values.push_back(v);
  }

  return values;
}

/// A temporary directory, removed when the object goes out of scope

struct TempDir
{
  std::string path;  ///< Path of the directory, with a slash at the end

  TempDir ()
  {
    const char*  tmp = std::getenv("TMPDIR");

    path = std::string(tmp && *tmp ? tmp : "/tmp") + "/eagle-testio-XXXXXX";

    if (! ::mkdtemp(&path[0]))
    {
      throw jem::Exception("TempDir", "can not make a temporary directory");
    }

    path += "/";
  }

  ~TempDir ()
  {
    // The tests only write files, no directories

    if (DIR* dir = ::opendir(path.c_str()))
    {
      while (const dirent* entry = ::readdir(dir))
      {
        ::unlink((path + entry->d_name).c_str());
      }

      ::closedir(dir);
    }

    ::rmdir(path.c_str());
  }

  /// The path of a file in the directory.

  String file (const char* name) const
  {
    // String(const char*) does not copy: format() does

    return String::format("%s", (path + name).c_str());
  }
};

//-----------------------------------------------------------------------
//   main
//-----------------------------------------------------------------------

/// Run all checks; the exit status is non-zero if any check fails.

int main ()
{
  TempDir tmp;

  return run([&]()
  {
    // -------------------------------------------------------------
    //  LodiModel
    // -------------------------------------------------------------

    block("Lodi: load and displacement of a node group", [&]()
    {
      Fixture fx;

      setup(fx, "Lodi").set("group", "right");
      fx.init();

      stretch(fx, 0.1);
      fx.getIntVector();

      Vector load = lodiVar(fx, "load");
      Vector disp = lodiVar(fx, "disp");

      check("one entry per dof type", (double) load.size(), 2.0);
      check("load x = sigma_xx A = 10", load[0], 10.0);
      check("load y",                   load[1],  0.0, 1.0e-12);
      check("mean disp x",              disp[0],  0.1);
      check("mean disp y",              disp[1],  0.0);

      // GET_MATRIX0 updates the variables too

      stretch(fx, 0.2);

      Matrix K;
      Vector f;

      fx.getMatrix(K, f);

      check("after GET_MATRIX0: load", lodiVar(fx, "load")[0], 20.0);
    });

    block("Lodi: node IDs instead of a group", [&]()
    {
      Fixture fx;

      IdxVector  ids(2);
      Properties e = setup(fx, "Lodi");

      ids[0] = fx.nodes.getNodeID(1);
      ids[1] = fx.nodes.getNodeID(2);

      e.set("nodes", ids);
      fx.init();

      stretch(fx, 0.1);
      fx.getIntVector();

      check("load x", lodiVar(fx, "load")[0], 10.0);
    });

    block("Lodi: output file on COMMIT", [&]()
    {
      Fixture fx;

      const String file = tmp.file("lodi.dat");

      Properties e = setup(fx, "Lodi");

      e.set("group", "right");
      e.set("file",  file);
      fx.init();

      fx.globdat.set(Globdat::TIME, 0.5);

      stretch(fx, 0.1);
      fx.getIntVector();
      fx.action(Actions::COMMIT);

      stretch(fx, 0.2);
      fx.getIntVector();
      fx.action(Actions::COMMIT);

      // closing the model flushes and closes the file

      fx.model = nullptr;
      fx.globdat.clear();

      std::istringstream  in(readFile(tmp.path + "lodi.dat"));
      std::vector<double> row;
      std::string         line;
      idx_t               lines = 0;

      while (std::getline(in, line))
      {
        if (line.empty())
        {
          continue;
        }

        std::istringstream ls(line);
        double             v;

        row.clear();

        while (ls >> v)
        {
          row.push_back(v);
        }

        lines++;
      }

      check("one line per commit", (double) lines, 2.0);
      check("columns: time, (disp, load) per dof type",
            (double) row.size(), 5.0);

      if (row.size() == 5)
      {
        check("time",   row[0], 0.5);
        check("disp x", row[1], 0.2);
        check("load x", row[2], 20.0);
      }
    });

    block("Lodi: input rejection", [&]()
    {
      {
        Fixture fx;

        setup(fx, "Lodi");

        checkTrue("neither nodes nor group", throws([&]() { fx.init(); }));
      }
      {
        Fixture fx;

        Properties e = setup(fx, "Lodi");

        e.set("group", "right");
        e.set("nodes", makeIdx({1}));

        checkTrue("both nodes and group", throws([&]() { fx.init(); }));
      }
    });

    // -------------------------------------------------------------
    //  ParaviewModule
    // -------------------------------------------------------------

    auto paraview = [&](Fixture& fx, const char* name, idx_t interval)
    {
      setup(fx, nullptr);
      fx.init();

      Properties p = fx.props.makeProps("paraview");

      p.set("elements",      "all");
      p.set("fileName",      tmp.file(name));
      p.set("printInterval", interval);
      p.set("pointData",     strings({"stress"}));
      p.set("cellData",      strings({"stress", "strain"}));

      Ref<Module> mod = jive::app::ModuleFactory::newInstance(
        "Paraview", "paraview", fx.conf, fx.props, fx.globdat);

      // as jive's ChainModule does: configure (reads the properties),
      // then init

      mod->configure(fx.props, fx.globdat);
      mod->init(fx.conf, fx.props, fx.globdat);

      return mod;
    };

    // The module prints the step before OLD_TIME_STEP

    auto runStep = [](Fixture& fx, Ref<Module> mod, int step, bool ok = true)
    {
      fx.globdat.set(Globdat::OLD_TIME_STEP, step + 1);
      fx.globdat.set(XProps::ACCEPTED, ok);
      mod->run(fx.globdat);
    };

    block("Paraview: .vtu content", [&]()
    {
      Fixture     fx;
      Ref<Module> mod = paraview(fx, "out", 1);

      stretch(fx, 0.1);
      runStep(fx, mod, 0);

      const std::string vtu = tmp.path + "out_p0_0.vtu";

      checkTrue("file out_p0_0.vtu", exists(vtu));

      const std::string text = readFile(vtu);

      checkTrue("4 points, 2 cells",
                text.find("NumberOfPoints=\"4\" NumberOfCells=\"2\"")
                != std::string::npos);
      checkTrue("closed", text.find("</VTKFile>") != std::string::npos);

      std::vector<double> ux    = dataArray(text, "ux");
      std::vector<double> types = dataArray(text, "types");
      std::vector<double> conn  = dataArray(text, "connectivity");
      std::vector<double> sp    = dataArray(text, "stress");

      check("ux values", (double) ux.size(), 4.0);

      if (ux.size() == 4)
      {
        check("ux node 1 (x = 1)", ux[1], 0.1);
        check("ux node 3 (x = 0)", ux[3], 0.0);
      }

      check("cell types: VTK triangle (5)",
            (double) types.size() + (types.empty() ? 0.0 : types[0] + types[1]),
            2.0 + 10.0);
      check("connectivity entries", (double) conn.size(), 6.0);

      // pointData stress: 4 nodes x 4 components (xx yy zz xy);
      // sigma_xx = E u_x,x = 10 everywhere

      check("nodal stress entries", (double) sp.size(), 16.0);

      if (sp.size() == 16)
      {
        check("nodal sigma_xx", sp[4], 10.0);
        check("nodal sigma_yy", sp[5],  0.0);
      }

      // cellData: the second "stress" array, and "strain"

      const size_t cpos = text.find("<CellData>");

      checkTrue("CellData written", cpos != std::string::npos);

      if (cpos != std::string::npos)
      {
        std::vector<double> sc = dataArray(text.substr(cpos), "stress");
        std::vector<double> ec = dataArray(text.substr(cpos), "strain");

        check("cell stress entries", (double) sc.size(), 8.0);
        check("cell strain entries", (double) ec.size(), 8.0);

        if (sc.size() == 8 && ec.size() == 8)
        {
          check("cell sigma_xx", sc[4], 10.0);
          check("cell eps_xx",   ec[0],  0.1);
        }
      }
    });

    block("Paraview: .pvd collection, interval and rejected steps", [&]()
    {
      Fixture     fx;
      Ref<Module> mod = paraview(fx, "series", 2);

      fx.globdat.set(Globdat::OLD_TIME, 0.0);

      for (int step = 0; step < 5; step++)
      {
        fx.globdat.set(Globdat::OLD_TIME, 0.1 * step);
        runStep(fx, mod, step, step != 4);
      }

      checkTrue("step 0 written", exists(tmp.path + "series_p0_0.vtu"));
      checkTrue("step 1 skipped (interval 2)",
                ! exists(tmp.path + "series_p0_1.vtu"));
      checkTrue("step 2 written", exists(tmp.path + "series_p0_2.vtu"));
      checkTrue("step 4 not accepted: skipped",
                ! exists(tmp.path + "series_p0_4.vtu"));

      const std::string pvd = readFile(tmp.path + "series.pvd");

      check("pvd entries", (double) countOf(pvd, "<DataSet"), 2.0);
      checkTrue("time stamp of step 2",
                pvd.find("timestep='0.2") != std::string::npos ||
                pvd.find("timestep=\"0.2") != std::string::npos);
      checkTrue("pvd closed", pvd.find("</VTKFile>") != std::string::npos);
    });
  });
}
