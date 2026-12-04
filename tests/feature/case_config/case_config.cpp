/* This file is part of FreeLB
 *
 * Copyright (C) 2024 Yuan Man
 *
 * FreeLB is free software: you can redistribute it and/or modify it under the terms of
 * the GNU General Public License as published by the Free Software Foundation, either
 * version 3 of the License, or (at your option) any later version.
 */

// feature/case_config: the common block is physics-free; a flow block and a
// user-defined thermal block are composed beside it.

#include "config/common.h"
#include "config/flow.h"
#include "io/ini_reader.h"

#include <sstream>

#include "../../test_util.h"

using T = double;

// A user-defined physics block: FreeLB does not know or require it.  This is
// what a thermal-only case looks like, with its own tolerance key.
struct ThermalParams {
  T tdiff;
  T tcond;
  T sheat;
  T rtt;
  T t_init;
  T t_wall;
  T tol;
};

ThermalParams readThermal(const iniReader& reader) {
  ThermalParams p;
  p.tdiff = reader.getValue<T>("Thermal_Property", "TDiff");
  p.tcond = reader.getValue<T>("Thermal_Property", "T_Cond");
  p.sheat = reader.getValue<T>("Thermal_Property", "SHeatCap");
  p.rtt = reader.getValue<T>("Thermal_Property", "RTT");
  p.t_init = reader.getValue<T>("Init_Conditions", "T");
  p.t_wall = reader.getValue<T>("Boundary_Conditions", "T_Wall");
  p.tol = reader.getValue<T>("tolerance", "tol");
  return p;
}

int main() {
  // canonical spelling, common block + flow block
  iniReader canonical("canonical.ini");
  flbcfg::CommonConfig<T> a = flbcfg::readCommon<T>(canonical, 2);
  flbcfg::FlowConfig<T> af = flbcfg::readFlow<T>(canonical, 2);
  CHECK_EQ(a.dim, 2);
  CHECK_EQ(a.thread_num, 3);
  CHECK_EQ(a.grid.N[0], 40);
  CHECK_EQ(a.grid.N[1], 30);
  CHECK_EQ(a.grid.N[2], 1);
  CHECK_NEAR(a.grid.cell_len, 0.5, 1e-12);
  CHECK_EQ(a.grid.block_cell_len, 8);
  CHECK_EQ(a.run.max_step, 100);
  CHECK_EQ(a.run.output_step, 10);
  CHECK_EQ(a.checkpoint.restart, 1);
  CHECK_EQ(a.checkpoint.checkpoint_step, 5);
  CHECK_EQ(a.checkpoint.restart_dir, std::string("./snap"));
  CHECK_EQ(a.work_dir, std::string("./out"));
  CHECK_NEAR(af.rho_ref, 1.0, 1e-12);
  CHECK_NEAR(af.kine_visc, 0.1, 1e-12);
  CHECK_NEAR(af.u_ini[0], 0.01, 1e-12);
  CHECK_NEAR(af.u_ini[1], 0.02, 1e-12);
  CHECK_NEAR(af.u_max, 0.3, 1e-12);
  CHECK_NEAR(af.u_wall[0], 0.4, 1e-12);
  CHECK_NEAR(af.u_wall[1], 0.5, 1e-12);
  CHECK_NEAR(af.rt, 0.7, 1e-12);
  CHECK_NEAR(af.tol, 1e-6, 1e-15);
  CHECK_EQ(canonical.reportUnused(), std::size_t(0));

  // legacy spelling: [Phys_Prop], [ICs], [BCs], CharU, scalar U_Wall,
  // BlockCellNx and the indexed U_Ini keys
  iniReader legacy("legacy.ini");
  flbcfg::CommonConfig<T> b = flbcfg::readCommon<T>(legacy, 2);
  flbcfg::FlowConfig<T> bf = flbcfg::readFlow<T>(legacy, 2);
  CHECK_EQ(b.thread_num, 2);
  CHECK_EQ(b.grid.N[0], 20);
  CHECK_EQ(b.grid.N[1], 10);
  CHECK_EQ(b.grid.block_cell_len, 0);
  CHECK_EQ(b.grid.block_cell_nx, 4);
  CHECK_NEAR(bf.rho_ref, 2.0, 1e-12);
  CHECK_NEAR(bf.u_ini[0], 0.1, 1e-12);
  CHECK_NEAR(bf.u_max, 0.9, 1e-12);       // CharU under [LB]
  CHECK_NEAR(bf.u_wall[0], 0.6, 1e-12);   // scalar U_Wall
  CHECK_NEAR(bf.rt, 0.8, 1e-12);
  CHECK_EQ(legacy.reportUnused(), std::size_t(0));

  // grid from a geometry record when [Mesh] omits it; the file has no
  // physics sections at all
  iniReader geometry("geometry.ini");
  flbcfg::CommonConfig<T> g = flbcfg::readCommon<T>(geometry, 3, false);
  CHECK(!g.grid.from_file);
  CHECK(flbcfg::reconcileGrid(g, 8, 9, 10, 0.5));
  CHECK_EQ(g.grid.N[0], 8);
  CHECK_EQ(g.grid.N[1], 9);
  CHECK_EQ(g.grid.N[2], 10);
  CHECK_NEAR(g.grid.cell_len, 0.5, 1e-12);
  CHECK_EQ(geometry.reportUnused(), std::size_t(0));

  // an explicit grid is cross-checked, not silently overridden
  CHECK(flbcfg::reconcileGrid(a, 40, 30, 1, 0.5));
  CHECK(!flbcfg::reconcileGrid(a, 41, 30, 1, 0.5));

  // a mistyped optional key must show up in the audit, with the file's own
  // spelling of the section and key
  iniReader unused("unused.ini");
  flbcfg::CommonConfig<T> u = flbcfg::readCommon<T>(unused, 2);
  flbcfg::FlowConfig<T> uf = flbcfg::readFlow<T>(unused, 2);
  CHECK_NEAR(uf.rt, 0.7, 1e-12);
  std::ostringstream sink;
  CHECK_EQ(unused.reportUnused(sink), std::size_t(1));
  CHECK(sink.str().find("[MESH]") != std::string::npos);
  CHECK(sink.str().find("Typo_Key") != std::string::npos);

  // section and key names are case-insensitive
  iniReader mixed("mixedcase.ini");
  flbcfg::CommonConfig<T> m = flbcfg::readCommon<T>(mixed, 2);
  flbcfg::FlowConfig<T> mf = flbcfg::readFlow<T>(mixed, 2);
  CHECK_EQ(m.thread_num, 4);
  CHECK_EQ(m.grid.N[0], 21);
  CHECK_EQ(m.grid.N[1], 11);
  CHECK_NEAR(m.grid.cell_len, 2.0, 1e-12);
  CHECK_EQ(m.grid.block_cell_len, 5);
  CHECK_NEAR(mf.rho_ref, 1.5, 1e-12);
  CHECK_NEAR(mf.kine_visc, 0.3, 1e-12);
  CHECK_NEAR(mf.u_ini[0], 0.1, 1e-12);
  CHECK_NEAR(mf.u_ini[1], 0.2, 1e-12);
  CHECK_NEAR(mf.u_max, 0.4, 1e-12);
  CHECK_NEAR(mf.u_wall[0], 0.5, 1e-12);
  CHECK_NEAR(mf.u_wall[1], 0.6, 1e-12);
  CHECK_NEAR(mf.rt, 0.9, 1e-12);
  CHECK_EQ(m.run.max_step, 60);
  CHECK_EQ(m.run.output_step, 6);
  CHECK_NEAR(mf.tol, 1e-7, 1e-15);
  CHECK_EQ(mixed.reportUnused(), std::size_t(0));

  // a thermal-only case: readCommon must not require any flow key, and the
  // physics block is the user's own
  iniReader thermal("thermal.ini");
  flbcfg::CommonConfig<T> tc = flbcfg::readCommon<T>(thermal, 2);
  ThermalParams tp = readThermal(thermal);
  CHECK_EQ(tc.grid.N[0], 10);
  CHECK_EQ(tc.grid.N[1], 8);
  CHECK_NEAR(tc.grid.cell_len, 0.25, 1e-12);
  CHECK_EQ(tc.run.max_step, 20);
  CHECK_NEAR(tp.tdiff, 0.1, 1e-12);
  CHECK_NEAR(tp.tcond, 2.5, 1e-12);
  CHECK_NEAR(tp.sheat, 1.5, 1e-12);
  CHECK_NEAR(tp.rtt, 0.7, 1e-12);
  CHECK_NEAR(tp.t_init, 300.0, 1e-12);
  CHECK_NEAR(tp.t_wall, 400.0, 1e-12);
  CHECK_NEAR(tp.tol, 1e-6, 1e-15);
  CHECK_EQ(thermal.reportUnused(), std::size_t(0));

  return flbtest::summary("feature/case_config");
}
