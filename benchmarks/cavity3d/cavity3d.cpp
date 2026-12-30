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

// cavity3d.cpp

// Lid-driven cavity flow 3d
// this is a benchmark for the freeLB

// the top wall is set with a constant velocity,
// while the other walls are set with a no-slip boundary condition
// Bounce-Back-like method is used:
// Bounce-Back-Moving-Wall method for the top wall
// Bounce-Back method for the other walls

// block data structure is used

#include "freelb.h"
#include "freelb.hh"

#include "utils/field_checksum.h"

#include <fstream>
#include <cstring>

#include "../../tests/test_sim.h"

using T = FLOAT;
using LatSet = D3Q19<T>;
using flbtest::AABBFlag;
using flbtest::BBMovingWallFlag;
using flbtest::BouncebackFlag;
using flbtest::VoidFlag;

/*----------------------------------------------
                Simulation Parameters
-----------------------------------------------*/
int Ni;
int Nj;
int Nk;
T Cell_Len;
T RT;
int Thread_Num;
int Block_Num;

// physical properties
T rho_ref;    // g/mm^3
T Kine_Visc;  // mm^2/s kinematic viscosity of the liquid
// init conditions
T U_Max;

// bcs
Vector<T, 3> U_Wall;  // mm/s

// Simulation settings
int MaxStep;

void readParam() {
  iniReader param_reader("cavity3d.ini");
  // parallel
  Thread_Num = param_reader.getValue<int>("parallel", "thread_num");
  Block_Num = param_reader.getValue<int>("parallel", "block_num");
  // mesh
  Ni = param_reader.getValue<int>("Mesh", "Ni");
  Nj = param_reader.getValue<int>("Mesh", "Nj");
  Nk = param_reader.getValue<int>("Mesh", "Nk");
  Cell_Len = param_reader.getValue<T>("Mesh", "Cell_Len");
  // physical properties
  rho_ref = param_reader.getValue<T>("Physical_Property", "rho_ref");
  Kine_Visc = param_reader.getValue<T>("Physical_Property", "Kine_Visc");
  // init conditions
  U_Max = param_reader.getValue<T>("Init_Conditions", "U_Max");
  // bcs
  U_Wall[0] = param_reader.getValue<T>("Boundary_Conditions", "Velo_Wall0");
  U_Wall[1] = param_reader.getValue<T>("Boundary_Conditions", "Velo_Wall1");
  U_Wall[2] = param_reader.getValue<T>("Boundary_Conditions", "Velo_Wall2");
  // LB
  RT = param_reader.getValue<T>("LB", "RT");
  // Simulation settings
  MaxStep = param_reader.getValue<int>("Simulation_Settings", "TotalStep");
#ifdef _OPENMP
  // get max thread number
  Thread_Num = omp_get_max_threads();
#endif

  std::cout << "------------Simulation Parameters:-------------\n" << std::endl;
  std::cout << "[Simulation_Settings]:" << "TotalStep:         " << MaxStep << "\n"
#ifdef _OPENMP
            << "Running on " << Thread_Num << " threads\n"
#endif
            << "----------------------------------------------" << std::endl;
}

int main(int argc, char** argv) {
  bool dumpProfile = false;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--dump-profile") == 0) {
      dumpProfile = true;
    } else {
      std::cerr << "usage: cavity3d [--dump-profile]\n";
      return 2;
    }
  }

  Printer::Print_BigBanner(std::string("Initializing..."));

  readParam();

  // converters
  BaseConverter<T> BaseConv(LatSet::cs2);
  BaseConv.ConvertFromRT(Cell_Len, RT, rho_ref, Ni * Cell_Len, U_Max, Kine_Visc);

  // ------------------ define geometry ------------------
  AABB<T, 3> cavity(Vector<T, 3>{},
                    Vector<T, 3>(T(Ni * Cell_Len), T(Nj * Cell_Len), T(Nk * Cell_Len)));
  AABB<T, 3> toplid = flbtest::movingLid(cavity, 2);
  BlockGeometry3D<T> Geo(Ni, Nj, Nk, Block_Num, cavity, Cell_Len);

  // ------------------ define flag field ------------------
  BlockFieldManager<FLAG, T, 3> FlagFM(Geo, VoidFlag);
  flbtest::initCavityFlags<LatSet>(FlagFM, cavity, toplid);

  // ------------------ define lattice ------------------
  using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
  using CELL = Cell<T, LatSet, FIELDS>;
  ValuePack InitValues(BaseConv.getLatRhoInit(), Vector<T, 3>{}, T{});
  // lattice
  BlockLatticeManager<T, LatSet, FIELDS> NSLattice(Geo, InitValues, BaseConv);
  // set initial value of field
  Vector<T, 3> LatU_Wall = BaseConv.getLatticeU(U_Wall);
  NSLattice.getField<VELOCITY<T, LatSet::d>>().forEach(
    toplid, FlagFM, BBMovingWallFlag,
    [&](auto& field, std::size_t id) { field.SetField(id, LatU_Wall); });

  // bcs
  BBLikeFixedBlockBdManager<bounceback::normal<CELL>, BlockLatticeManager<T, LatSet, FIELDS>, BlockFieldManager<FLAG, T, 3>>
    NS_BB("NS_BB", NSLattice, FlagFM, BouncebackFlag, VoidFlag);
  BBLikeFixedBlockBdManager<bounceback::movingwall<CELL>, BlockLatticeManager<T, LatSet, FIELDS>, BlockFieldManager<FLAG, T, 3>>
    NS_BBMW("NS_BBMW", NSLattice, FlagFM, BBMovingWallFlag, VoidFlag);
  BlockBoundaryManager BM(&NS_BB, &NS_BBMW);

  // define task/ dynamics:
  // bulk task
  using BulkTask = tmp::Key_TypePair<AABBFlag, collision::BGK<moment::rhoU<CELL>, equilibrium::SecondOrder<CELL>>>;
  // BCs task as a collision process, if used, bcs will be handled in the collision process
  using BBTask = tmp::Key_TypePair<BouncebackFlag, collision::BounceBack<CELL>>;
  using BBMVTask = tmp::Key_TypePair<BBMovingWallFlag, collision::BounceBackMovingWall<CELL>>;
  // task executor
  using NSTask = TaskSelector<std::uint8_t, CELL, BulkTask, BBTask, BBMVTask>;

  // task: update rho and u
  using RhoUtask = tmp::Key_TypePair<AABBFlag, moment::rhoU<CELL, true>>;
  using RhoUTask = TaskSelector<std::uint8_t, CELL, RhoUtask>;

  Printer::Print_BigBanner(std::string("Start Calculation..."));
  std::cout << "Total Cells: " << Geo.getTotalCellNum() << std::endl;

  // count and timer
  Timer MainLoopTimer;

  for(int i = 0; i < 10; ++i){
    NSLattice.ApplyCellDynamics<NSTask>(FlagFM);
    NSLattice.Stream();
  }

  MainLoopTimer.START_TIMER();
  while (MainLoopTimer() < MaxStep) {
    NSLattice.ApplyCellDynamics<NSTask>(FlagFM);
    NSLattice.Stream();
    ++MainLoopTimer;
  }
  MainLoopTimer.END_TIMER();

  // distribution-function checksum; same accumulation order per cell as the
  // GPU solver, for GPU/CPU comparison
  flbdiag::PrintChecksum(
      "[cavity3d]",
      flbdiag::PopChecksumHost(NSLattice.getBlockLat(0).getField<POP<T, LatSet::q>>(),
                                  NSLattice.getBlockLat(0).getN(), LatSet::q));

  // full-field velocity dump for CPU/GPU profile comparison (opt-in)
  if (dumpProfile) {
    NSLattice.ApplyCellDynamics<RhoUTask>(FlagFM);
    auto& uarr =
        NSLattice.getBlockLat(0).getField<VELOCITY<T, LatSet::d>>().getField(0);
    const std::size_t n = NSLattice.getBlockLat(0).getN();
    std::ofstream pf("profile_cpu.txt");
    for (std::size_t i = 0; i < n; ++i) {
      const Vector<T, 3> u = uarr.getdataPtr(i)[0];
      pf << u[0] << " " << u[1] << " " << u[2] << "\n";
    }
  }

  Printer::Print_BigBanner(std::string("Calculation Complete!"));
  MainLoopTimer.Print_MainLoopPerformance(Geo.getOwnedCellNum(), Geo.getTotalCellNum());
  Printer::Endl();

  return 0;
}