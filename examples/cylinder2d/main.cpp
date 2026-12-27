/* This file is part of FreeLB
 *
 * Copyright (C) 2024 Yuan Man
 * E-mail contact: ymmanyuan@outlook.com
 * The most recent progress of FreeLB will be updated at
 * <https://github.com/zdxying/FreeLB>
 *
 * FreeLB is free software: you can redistribute it and/or modify it under the terms of
 * the GNU General Public License as published by the Free Software Foundation, either
 * version 3 of the License, or (at your option) any later version.
 *
 * FreeLB is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
 * PURPOSE. See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along with FreeLB. If
 * not, see <https://www.gnu.org/licenses/>.
 *
 */

// main.cpp
// Native cylinder2d baseline: static cylinder in a 2D channel with open inlet/outlet.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

#include "freelb.h"
#include "freelb.hh"
#include "config/common.h"
#include "cylinder2d_sim.h"
#include "cylinder2d_sim.hh"

using T = FLOAT;
using Sim = flbdemo::Cylinder2DSim<T>;

int Thread_Num = 1;

int main() {
  iniReader reader("cylinder2d.ini");
  flbcfg::CommonConfig<T> common = flbcfg::readCommon<T>(reader, 2);

  flbdemo::Cylinder2DParams<T> params;
  params.nx = common.grid.N[0];
  params.ny = common.grid.N[1];
  params.u_inlet = reader.getValueOr<T>("Flow", "U_Inlet", T(0.06));
  params.tau = reader.getValueOr<T>("Flow", "Tau", T(0.56));
  params.radius = reader.getValueOr<T>("Cylinder", "radius", T(10));
  params.cx = reader.getValueOr<T>("Cylinder", "center_x", T(params.nx) * T(0.25));
  params.cy = reader.getValueOr<T>("Cylinder", "center_y", T(params.ny) * T(0.5));
  const int max_step = common.run.max_step;
  const int output_step = std::max(common.run.output_step, 1);
  reader.reportUnused();

  std::cout << "[cylinder2d] " << params.nx << "x" << params.ny
            << " U_inlet=" << params.u_inlet << " tau=" << params.tau
            << " radius=" << params.radius << " centre=(" << params.cx << ","
            << params.cy << ") steps=" << max_step << std::endl;

  Sim sim(params);

  vtm::ScalarWriter RhoWriter("Rho", sim.getLattice().getField<RHO<T>>());
  vtm::VectorWriter VecWriter("Velocity", sim.getLattice().getField<VELOCITY<T, 2>>());
  vtm::vtmWriter<T, 2> NSWriter("cylinder2d", sim.getGeometry());
  NSWriter.addWriterSet(RhoWriter, VecWriter);
  NSWriter.WriteBinary(0);

  const std::size_t owned = static_cast<std::size_t>(params.nx) * params.ny;
  double sim_seconds = 0.0;
  int step = 0;
  while (step < max_step) {
    const int n = std::min(output_step, max_step - step);
    const auto t0 = std::chrono::steady_clock::now();
    sim.step(n);
    const auto t1 = std::chrono::steady_clock::now();
    sim_seconds += std::chrono::duration<double>(t1 - t0).count();
    step += n;
    sim.refreshMacroscopic();
    NSWriter.WriteBinary(step);
    const double mlups = static_cast<double>(step) * static_cast<double>(owned) /
                         sim_seconds / 1e6;
    std::cout << "[Step: " << step << "]  MLUPs: " << mlups << std::endl;
  }

  const double mlups = static_cast<double>(max_step) * static_cast<double>(owned) /
                       sim_seconds / 1e6;
  std::cout << "[cylinder2d] steps=" << max_step << " owned=" << owned
            << " time=" << sim_seconds << " s average_MLUPs=" << mlups << std::endl;
  return 0;
}
