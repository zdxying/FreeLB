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

// bench_common.h
//
// Shared implementation of the 2D and 3D plain communication benchmarks:
// three lattice exchanges (partial / full / all) and the field exchange, each
// as a complete step and as the exchange on its own, plus message layout.

#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <set>
#include <type_traits>
#include <vector>

#include "freelb.h"
#include "freelb.hh"
#include "legacy_comm.h"

namespace plaincomm {

constexpr std::uint8_t VoidFlag = std::uint8_t(1);
constexpr std::uint8_t AABBFlag = std::uint8_t(2);
constexpr std::uint8_t BouncebackFlag = std::uint8_t(4);
constexpr std::uint8_t BBMovingWallFlag = std::uint8_t(8);

// Lid-driven cavity on a fixed block grid, same setup as the other benchmarks.
template <int Dim>
struct Sim {
  using T = FLOAT;
  using LatSet = std::conditional_t<Dim == 2, D2Q9<T>, D3Q19<T>>;
  using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
  using CELL = Cell<T, LatSet, FIELDS>;
  using BulkTask =
    tmp::Key_TypePair<AABBFlag, collision::BGK<moment::rhoU<CELL>, equilibrium::SecondOrder<CELL>>>;
  using BBTask = tmp::Key_TypePair<BouncebackFlag, collision::BounceBack<CELL>>;
  using BBMVTask = tmp::Key_TypePair<BBMovingWallFlag, collision::BounceBackMovingWall<CELL>>;
  using TaskCollection = tmp::TupleWrapper<BulkTask, BBTask, BBMVTask>;
  using NSTask = tmp::TaskSelector<TaskCollection, std::uint8_t, CELL>;
  using GeoHelperT = std::conditional_t<Dim == 2, BlockGeometryHelper2D<T>, BlockGeometryHelper3D<T>>;
  using GeoT = std::conditional_t<Dim == 2, BlockGeometry2D<T>, BlockGeometry3D<T>>;

  AABB<T, Dim> cavity;
  AABB<T, Dim> toplid;
  GeoHelperT GeoHelper;
  GeoT* Geo;
  BlockFieldManager<FLAG, T, LatSet::d>* FlagFM;
  BaseConverter<T> Conv;
  BlockLatticeManager<T, LatSet, FIELDS>* Lattice;

  Sim(int N, int b, bool rcb)
      : cavity(makeCavity(N)),
        toplid(makeToplid(N)),
        GeoHelper(makeGeoHelper(N, cavity)),
        Geo(nullptr),
        FlagFM(nullptr),
        Conv(LatSet::cs2),
        Lattice(nullptr) {
    if constexpr (Dim == 2) {
      GeoHelper.CreateBlocks(b, b);
    } else {
      GeoHelper.CreateBlocks(b, b, b);
    }
    GeoHelper.LoadBalancing(mpi().getSize(), rcb);
    Geo = new GeoT(GeoHelper);
    Conv.ConvertFromRT(T(1), T(0.56), T(0.001), T(N), T(0.1), T(0.02));
    FlagFM = new BlockFieldManager<FLAG, T, LatSet::d>(*Geo, VoidFlag);
    FlagFM->forEach(cavity,
                    [&](FLAG& field, std::size_t id) { field.SetField(id, AABBFlag); });
    FlagFM->template SetupBoundary<LatSet>(cavity, BouncebackFlag);
    FlagFM->forEach(toplid, [&](FLAG& field, std::size_t id) {
      if (util::isFlag(field.get(id), BouncebackFlag))
        field.SetField(id, BBMovingWallFlag);
    });
    ValuePack<T, Vector<T, LatSet::d>, T> iv(Conv.getLatRhoInit(),
                                             Vector<T, LatSet::d>{}, T{});
    Lattice = new BlockLatticeManager<T, LatSet, FIELDS>(*Geo, iv, Conv);
    Vector<T, LatSet::d> LatU_Wall = Conv.getLatticeU(wallVelocity());
    Lattice->template getField<VELOCITY<T, LatSet::d>>().forEach(
      toplid, *FlagFM, BBMovingWallFlag,
      [&](auto& field, std::size_t id) { field.SetField(id, LatU_Wall); });
  }
  ~Sim() {
    delete Lattice;
    delete FlagFM;
    delete Geo;
  }

  std::size_t ownedCells() { return GeoHelper.getTotalBaseCellNum(); }

 private:
  static AABB<T, Dim> makeCavity(int N) {
    if constexpr (Dim == 2) {
      return AABB<T, Dim>(Vector<T, Dim>{}, Vector<T, Dim>{T(N), T(N)});
    } else {
      return AABB<T, Dim>(Vector<T, Dim>{}, Vector<T, Dim>{T(N), T(N), T(N)});
    }
  }
  static AABB<T, Dim> makeToplid(int N) {
    if constexpr (Dim == 2) {
      return AABB<T, Dim>(T(1), T(N - 1), T(N - 1), T(N));
    } else {
      return AABB<T, Dim>(Vector<T, Dim>{T(1), T(1), T(N - 1)},
                          Vector<T, Dim>{T(N - 1), T(N - 1), T(N)});
    }
  }
  static GeoHelperT makeGeoHelper(int N, const AABB<T, Dim>& cav) {
    if constexpr (Dim == 2) {
      return GeoHelperT(N, N, cav, T(1), 20);
    } else {
      return GeoHelperT(N, N, N, cav, T(1), 20);
    }
  }
  static Vector<T, Dim> wallVelocity() {
    if constexpr (Dim == 2) {
      return Vector<T, Dim>{T(0.1), T(0)};
    } else {
      return Vector<T, Dim>{T(0.1), T(0), T(0)};
    }
  }
};

// communicators on this rank, distinct peer ranks, and cells per step
struct Layout {
  std::size_t comms{};
  std::size_t messages{};
  std::size_t cells{};
};

template <int Dim, typename SendList>
Layout layoutOf(Sim<Dim>& sim, SendList&& sendsOf) {
  Layout l;
  std::set<int> peers;
  for (auto& bl : sim.Lattice->getBlockLats()) {
    for (const DistributedComm& c : sendsOf(bl.getBlock().getCommunicator())) {
      ++l.comms;
      l.cells += c.Cells.size();
      peers.insert(c.TargetRank);
    }
  }
  l.messages = peers.size();
  return l;
}

inline void printLayout(const char* name, const Layout& l) {
  std::printf("[layout] %-8s communicators/step=%-5zu messages/step=%-3zu cells/step=%zu\n", name,
              l.comms, l.messages, l.cells);
}

template <int Dim>
int runBench(int argc, char** argv) {
  using SimT = Sim<Dim>;
  using T = typename SimT::T;
  using LatSet = typename SimT::LatSet;
  using NSTask = typename SimT::NSTask;
  static_assert(Dim == 2 || Dim == 3, "plain_comm supports 2D and 3D");
  constexpr int defaultN = Dim == 2 ? 120 : 64;
  constexpr int defaultBlocks = Dim == 2 ? 10 : 4;
  constexpr int defaultSteps = Dim == 2 ? 2000 : 200;
  constexpr int warmupSteps = Dim == 2 ? 50 : 20;

  mpi().init(&argc, &argv);
  const int N = argc > 1 ? std::atoi(argv[1]) : defaultN;
  const int b = argc > 2 ? std::atoi(argv[2]) : defaultBlocks;
  const int steps = argc > 3 ? std::atoi(argv[3]) : defaultSteps;
  const char* path = argc > 4 ? argv[4] : "plan";
  const char* mode = argc > 5 ? argv[5] : "every";
  const char* measure = argc > 6 ? argv[6] : "both";
  const bool rcb = argc > 7 && std::atoi(argv[7]) != 0;
  const bool legacy = std::strcmp(path, "legacy") == 0;
  const bool doStep = std::strcmp(measure, "comm") != 0;
  const bool doComm = std::strcmp(measure, "step") != 0;

  SimT sim(N, b, rcb);

  if (mpi().getRank() == 0) {
    if constexpr (Dim == 2) {
      std::printf("[config] Ni=%d blocks=%dx%d ranks=%d steps=%d path=%s mode=%s measure=%s rcb=%d\n",
                  N, b, b, mpi().getSize(), steps, path, mode, measure, static_cast<int>(rcb));
    } else {
      std::printf("[config] N=%d blocks=%dx%dx%d ranks=%d steps=%d path=%s mode=%s measure=%s rcb=%d\n",
                  N, b, b, b, mpi().getSize(), steps, path, mode, measure, static_cast<int>(rcb));
    }
  }

  const Layout dirL = layoutOf(sim, [](const Communicator& c) -> const std::vector<DistributedComm>& {
    return c.DirSends;
  });
  const Layout fullL = layoutOf(sim, [](const Communicator& c) -> const std::vector<DistributedComm>& {
    return c.MPIComm.Sends;
  });
  const Layout allL = layoutOf(sim, [](const Communicator& c) -> const std::vector<DistributedComm>& {
    return c.AllMPIComm.Sends;
  });
  if (mpi().getRank() == 0) {
    printLayout("partial", dirL);
    printLayout("full", fullL);
    printLayout("all", allL);
    printLayout("field", fullL);
  }
  {
    long local[3] = {static_cast<long>(fullL.comms), static_cast<long>(fullL.messages),
                     static_cast<long>(fullL.cells)};
    long world[3] = {0, 0, 0};
    MPI_Allreduce(local, world, 3, MPI_LONG, MPI_MAX, MPI_COMM_WORLD);
    if (mpi().getRank() == 0) {
      std::printf("[layout_world] full max_comms=%-5ld max_msgs=%-3ld max_cells=%ld\n",
                  world[0], world[1], world[2]);
    }
  }

  auto run = [&](const char* name, auto&& step, auto&& comm) {
    if (doStep) {
      for (int i = 0; i < warmupSteps; ++i) step();  // warmup
    }
    if (doComm) {
      for (int i = 0; i < warmupSteps; ++i) comm();  // warmup
    }
    // World-max batch time so a lighter rank does not set the reported pace;
    // MPI_Allreduce runs after t1, outside the timed region.
    double bestStep = 1e30;
    if (doStep) {
      for (int rep = 0; rep < 3; ++rep) {
        mpi().barrier();
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < steps; ++i) step();
        const auto t1 = std::chrono::steady_clock::now();
        double local = std::chrono::duration<double>(t1 - t0).count();
        double world = 0.0;
        MPI_Allreduce(&local, &world, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        bestStep = std::min(bestStep, world);
      }
    }
    double bestComm = 1e30;
    if (doComm) {
      for (int rep = 0; rep < 3; ++rep) {
        mpi().barrier();
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < steps; ++i) comm();
        const auto t1 = std::chrono::steady_clock::now();
        double local = std::chrono::duration<double>(t1 - t0).count();
        double world = 0.0;
        MPI_Allreduce(&local, &world, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        bestComm = std::min(bestComm, world);
      }
    }
    if (mpi().getRank() == 0) {
      const double owned = static_cast<double>(sim.ownedCells());
      if (doStep && doComm) {
        std::printf("[result] %-8s step=%8.1f us  comm=%7.1f us  MLUPS=%6.2f\n", name,
                    1e6 * bestStep / steps, 1e6 * bestComm / steps,
                    owned * steps / bestStep / 1e6);
      } else if (doComm) {
        std::printf("[result] %-8s comm=%7.1f us\n", name, 1e6 * bestComm / steps);
      } else {
        std::printf("[result] %-8s step=%8.1f us  MLUPS=%6.2f\n", name,
                    1e6 * bestStep / steps, owned * steps / bestStep / 1e6);
      }
    }
  };

  auto fullComm = [&] {
    if (legacy) {
      flblegacy::fullCommunicate<T, LatSet::q>(*sim.Lattice, false);
    } else {
      sim.Lattice->NormalFullCommunicate();
    }
  };
  auto allComm = [&] {
    if (legacy) {
      flblegacy::fullCommunicate<T, LatSet::q>(*sim.Lattice, true);
    } else {
      sim.Lattice->NormalAllCommunicate();
    }
  };
  auto fieldComm = [&] {
    if (legacy) {
      flblegacy::fieldCommunicate(*sim.FlagFM, false);
    } else {
      sim.FlagFM->NormalCommunicate();
    }
  };

  const bool every = std::strcmp(mode, "every") == 0;
  if (std::strcmp(mode, "partial") == 0) {
    if (legacy) {
      if (mpi().getRank() == 0) std::printf("[error] legacy path has no partial mode\n");
      return 1;
    }
    run("partial", [&] { sim.Lattice->Stream();
                        sim.Lattice->template ApplyCellDynamics<NSTask>(*sim.FlagFM);
                        sim.Lattice->NormalCommunicate(); },
        [&] { sim.Lattice->NormalCommunicate(); });
  }
  if (every || std::strcmp(mode, "full") == 0) {
    run("full",
        [&] { sim.Lattice->Stream();
              sim.Lattice->template ApplyCellDynamics<NSTask>(*sim.FlagFM);
              fullComm(); },
        fullComm);
  }
  if (every || std::strcmp(mode, "all") == 0) {
    run("all",
        [&] { sim.Lattice->Stream();
              sim.Lattice->template ApplyCellDynamics<NSTask>(*sim.FlagFM);
              allComm(); },
        allComm);
  }
  if (every || std::strcmp(mode, "field") == 0) {
    run("field", fieldComm, fieldComm);
  }

  double local[2] = {0.0, 0.0};
  for (const auto& bl : sim.Lattice->getBlockLats()) {
    const auto& pop = bl.template getField<POP<T, LatSet::q>>();
    for (unsigned int d = 0; d < LatSet::q; ++d) {
      const auto& arr = pop.getField(d);
      for (std::size_t i = 0; i < arr.size(); ++i) {
        const double v = static_cast<double>(arr[i]);
        local[0] += v;
        local[1] += v * v;
      }
    }
  }
  double world[2] = {0.0, 0.0};
  MPI_Allreduce(local, world, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  if (mpi().getRank() == 0) {
    std::printf("[checksum] path=%s mode=%s sum=%.17g sumsq=%.17g\n", path, mode, world[0],
                world[1]);
  }

  return 0;
}

}  // namespace plaincomm
