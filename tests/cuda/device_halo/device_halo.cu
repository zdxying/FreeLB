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

// device_halo.cu
//
// Same-rank multi-block, one process, through CuDevMultiBlockStep.
// `no-comm` is timed only; it is not a correct multi-block solution.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "freelb.h"
#include "freelb.hh"
#include "../../test_util.h"

using T = FLOAT;
using LatSet = D2Q9<T>;

static constexpr std::uint8_t VoidFlag = std::uint8_t(1);
static constexpr std::uint8_t AABBFlag = std::uint8_t(2);
static constexpr std::uint8_t BouncebackFlag = std::uint8_t(4);
static constexpr std::uint8_t BBMovingWallFlag = std::uint8_t(8);

static constexpr int kSteps = 50;
static constexpr int kBlocksX = 2;
static constexpr int kBlocksY = 2;
static constexpr int kNi = 64;
static constexpr int kNj = 64;
static constexpr int kBenchNi = 128;
static constexpr int kBenchNj = 128;
static constexpr int kBigNi = 512;
static constexpr int kBigNj = 256;
static constexpr int kBenchWarmup = 10;
static constexpr int kBenchSteps = 100;

using BlockMap = std::map<int, std::array<double, 3>>;

struct Sim {
  AABB<T, 2> cavity;
  AABB<T, 2> toplid;
  BlockGeometryHelper2D<T> GeoHelper;
  BlockGeometry2D<T>* Geo;
  BlockFieldManager<FLAG, T, LatSet::d>* FlagFM;
  BaseConverter<T> Conv;
  using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
  using cudevFIELDS = typename ExtractCudevFieldPack<FIELDS>::cudev_pack;
#ifdef FREELB_POP_FP16
  using CELL = cudev::RegCell<T, LatSet, cudevFIELDS>;
#else
  using CELL = cudev::Cell<T, LatSet, cudevFIELDS>;
#endif
  using PopStore = PopStorage<T>;
  using BulkTask =
    tmp::Key_TypePair<AABBFlag, collision::BGK<moment::rhoU<CELL>, equilibrium::SecondOrder<CELL>>>;
  using BBTask = tmp::Key_TypePair<BouncebackFlag, collision::BounceBack<CELL>>;
  using BBMVTask = tmp::Key_TypePair<BBMovingWallFlag, collision::BounceBackMovingWall<CELL>>;
  using TaskCollection = tmp::TupleWrapper<BulkTask, BBTask, BBMVTask>;
  using NSTask = tmp::TaskSelector<TaskCollection, std::uint8_t, CELL>;
  BlockLatticeManager<T, LatSet, FIELDS>* Lattice;

  Sim(int Ni, int Nj, int blockXNum, int blockYNum)
      : cavity(Vector<T, 2>{}, Vector<T, 2>{T(Ni), T(Nj)}),
        toplid(T(1), T((Nj - 1)), T(Ni - 1), T(Nj)),
        GeoHelper(Ni, Nj, cavity, T(1), 20),
        Geo(nullptr),
        FlagFM(nullptr),
        Conv(LatSet::cs2),
        Lattice(nullptr) {
    GeoHelper.CreateBlocks(blockXNum, blockYNum);
    GeoHelper.LoadBalancing(1);
    Geo = new BlockGeometry2D<T>(GeoHelper);

    Conv.ConvertFromRT(T(1), T(0.56), T(0.001), T(Ni), T(0.1), T(0.02));
    FlagFM = new BlockFieldManager<FLAG, T, LatSet::d>(*Geo, VoidFlag);
    FlagFM->forEach(cavity,
                    [&](FLAG& field, std::size_t id) { field.SetField(id, AABBFlag); });
    FlagFM->template SetupBoundary<LatSet>(cavity, BouncebackFlag);
    FlagFM->forEach(toplid, [&](FLAG& field, std::size_t id) {
      if (util::isFlag(field.get(id), BouncebackFlag)) field.SetField(id, BBMovingWallFlag);
    });
    ValuePack<T, Vector<T, LatSet::d>, T> initValues(T(1), Vector<T, LatSet::d>{}, T{});
    initValues =
      ValuePack<T, Vector<T, LatSet::d>, T>(Conv.getLatRhoInit(), Vector<T, LatSet::d>{}, T{});
    Lattice = new BlockLatticeManager<T, LatSet, FIELDS>(*Geo, initValues, Conv);
    applyTopLid();
  }

  ~Sim() {
    delete Lattice;
    delete FlagFM;
    delete Geo;
  }

  void applyTopLid() {
    Vector<T, LatSet::d> LatU_Wall = Conv.getLatticeU(Vector<T, 2>{T(0.1), T(0)});
    Lattice->getField<VELOCITY<T, LatSet::d>>().forEach(
      toplid, *FlagFM, BBMovingWallFlag,
      [&](auto& field, std::size_t id) { field.SetField(id, LatU_Wall); });
  }

  void upload() {
    for (auto& bl : Lattice->getBlockLats()) {
      auto& popf = bl.template getField<POP<T, LatSet::q>>();
      const T eps = T(0.01) * T(bl.getBlock().getBlockId() + 1);
      for (unsigned int d = 0; d < LatSet::q; ++d) {
        auto& arr = popf.getField(d);
        for (std::size_t i = 0; i < arr.size(); ++i) {
          arr[i] = static_cast<PopStore>(static_cast<float>(arr[i]) +
                                         static_cast<float>(eps));
        }
      }
      bl.template getField<POP<T, LatSet::q>>().copyToDevice();
      bl.template getField<RHO<T>>().copyToDevice();
      bl.template getField<VELOCITY<T, LatSet::d>>().copyToDevice();
    }
    FlagFM->copyToDevice();
  }

  void collideStream() {
    for (std::size_t i = 0; i < Lattice->getBlockLats().size(); ++i) {
      auto& bl = Lattice->getBlockLat(static_cast<int>(i));
      bl.template CuDevApplyCellDynamics<NSTask, CELL>(
        FlagFM->getBlockField(static_cast<int>(i)).getField(0));
      bl.CuDevStream();
    }
    check_launch("collideStream");
  }

  void stepLocal(bool skipHalo = false) {
    if (skipHalo) {
      collideStream();
    } else {
      Lattice->template CuDevMultiBlockStep<NSTask, CELL>(*FlagFM);
      check_launch("CuDevMultiBlockStep");
    }
  }

  void copyPopToHost() {
    for (auto& bl : Lattice->getBlockLats()) {
      bl.template getField<POP<T, LatSet::q>>().copyToHost();
    }
  }

  static void check_launch(const char* where) {
    cudaError_t err = cudaGetLastError();
    if (err != cudaSuccess) {
      std::cerr << "[device_halo] " << where << ": " << cudaGetErrorString(err)
                << std::endl;
      std::exit(1);
    }
  }

  static void sync_now(const char* where) {
    cudaError_t err = cudaDeviceSynchronize();
    if (err != cudaSuccess) {
      std::cerr << "[device_halo] " << where << ": " << cudaGetErrorString(err)
                << std::endl;
      std::exit(1);
    }
  }

  BlockMap checksum() const {
    BlockMap out;
    const int ol = 1;
    for (const auto& bl : Lattice->getBlockLats()) {
      auto& popf = bl.template getField<POP<T, LatSet::q>>();
      const int nx = bl.getNx(), ny = bl.getNy();
      double sum = 0, sumsq = 0, max = 0;
      for (int j = ol; j < ny - ol; ++j) {
        for (int i = ol; i < nx - ol; ++i) {
          const std::size_t id = static_cast<std::size_t>(j) * nx + i;
          for (unsigned int d = 0; d < LatSet::q; ++d) {
            const double v = static_cast<double>(popf.getField(d)[id]);
            sum += v;
            sumsq += v * v;
            max = std::abs(v) > max ? std::abs(v) : max;
          }
        }
      }
      auto& c = out[bl.getBlock().getBlockId()];
      c[0] += sum;
      c[1] += sumsq;
      c[2] = std::max(c[2], max);
    }
    return out;
  }

  std::size_t ownedCells() const {
    std::size_t n = 0;
    for (const auto& bl : Lattice->getBlockLats()) {
      n += static_cast<std::size_t>(bl.getNx() - 2) *
           static_cast<std::size_t>(bl.getNy() - 2);
    }
    return n;
  }

  void describe(const char* tag) const {
    std::cout << "[device_halo] " << tag << ": "
              << Lattice->getBlockLats().size() << " blocks; block ids";
    for (const auto& bl : Lattice->getBlockLats()) {
      std::cout << " " << bl.getBlock().getBlockId();
    }
    std::cout << std::endl;
  }
};

static BlockMap runHostReference() {
  Sim sim(kNi, kNj, kBlocksX, kBlocksY);
  sim.upload();
  for (int i = 0; i < kSteps; ++i) {
    sim.Lattice->template CuDevHostStagedStep<Sim::NSTask, Sim::CELL>(*sim.FlagFM);
  }
  sim.copyPopToHost();
  return sim.checksum();
}

static bool compareBlocks(const BlockMap& ref, const BlockMap& got, const char* tag) {
  CHECK_EQ(got.size(), ref.size());
  std::size_t compared = 0;
  for (const auto& kv : ref) {
    auto it = got.find(kv.first);
    if (it == got.end()) {
      CHECK(false);
      continue;
    }
    CHECK(it->second[0] == kv.second[0]);
    CHECK(it->second[1] == kv.second[1]);
    CHECK(it->second[2] == kv.second[2]);
    ++compared;
  }
  CHECK_EQ(compared, ref.size());
  if (flbtest::failures() == 0) {
    std::cout << "[device_halo] " << tag << ": " << got.size()
              << " blocks match the host-staged reference" << std::endl;
  }
  return flbtest::failures() == 0;
}

static void runLocal() {
  const BlockMap ref = runHostReference();
  CHECK(!ref.empty());

  Sim sim(kNi, kNj, kBlocksX, kBlocksY);
  sim.upload();
  sim.describe("local");
  const bool skip = std::getenv("FLB_DEVICE_HALO_SKIP") != nullptr;
  for (int i = 0; i < kSteps; ++i) sim.stepLocal(skip);
  sim.copyPopToHost();
  compareBlocks(ref, sim.checksum(), "local");
}

static void runLifetime() {
  const BlockMap ref = runHostReference();
  CHECK(!ref.empty());

  {
    Sim sim(kNi, kNj, kBlocksX, kBlocksY);
    sim.upload();
    for (int i = 0; i < kSteps; ++i) sim.stepLocal();
    Sim::sync_now("before manager teardown");
  }

  Sim sim(kNi, kNj, kBlocksX, kBlocksY);
  sim.upload();
  for (int i = 0; i < kSteps; ++i) sim.stepLocal();
  sim.copyPopToHost();
  compareBlocks(ref, sim.checksum(), "lifetime");
}

template <typename Step>
static double timeSteps(Step&& step, int warmup, int steps) {
  for (int i = 0; i < warmup; ++i) step();
  cudaError_t err = cudaDeviceSynchronize();
  if (err != cudaSuccess) {
    std::cerr << "[device_halo] warmup sync: " << cudaGetErrorString(err) << std::endl;
    std::exit(1);
  }
  const auto t0 = std::chrono::steady_clock::now();
  for (int i = 0; i < steps; ++i) step();
  err = cudaDeviceSynchronize();
  if (err != cudaSuccess) {
    std::cerr << "[device_halo] timed sync: " << cudaGetErrorString(err) << std::endl;
    std::exit(1);
  }
  const auto t1 = std::chrono::steady_clock::now();
  return std::chrono::duration<double>(t1 - t0).count();
}

static void runBenchLocal() {
  struct Case {
    const char* name;
    int kind;
  };
  const Case cases[] = {{"no-comm", 0}, {"device-local", 1}};
  for (const Case& c : cases) {
    Sim sim(kBenchNi, kBenchNj, kBlocksX, kBlocksY);
    sim.upload();
    if (c.kind == 1) sim.describe("bench device-local");
    auto step = [&]() {
      if (c.kind == 0) {
        sim.collideStream();
      } else {
        sim.stepLocal();
      }
    };
    const double t = timeSteps(step, kBenchWarmup, kBenchSteps);
    const double mlups = static_cast<double>(sim.ownedCells()) * kBenchSteps / t / 1e6;
    std::cout << "[device_halo/bench] " << c.name << ": "
              << (t / kBenchSteps * 1e3) << " ms/step, " << mlups
              << " MLUPS" << std::endl;
  }
}

static void runBenchLocalBig() {
  struct Config {
    const char* name;
    int bx;
    int by;
  };
  const Config configs[] = {
    {"2 blocks 2x1", 2, 1},
    {"4 blocks 2x2", 2, 2},
    {"4 blocks 4x1", 4, 1},
  };
  for (const Config& c : configs) {
    Sim sim(kBigNi, kBigNj, c.bx, c.by);
    sim.upload();
    sim.describe(c.name);
    const double tNo =
      timeSteps([&]() { sim.collideStream(); }, kBenchWarmup, kBenchSteps);
    const double tLocal =
      timeSteps([&]() { sim.stepLocal(); }, kBenchWarmup, kBenchSteps);
    const std::size_t cells = sim.ownedCells();
    const double mlupsNo = static_cast<double>(cells) * kBenchSteps / tNo / 1e6;
    const double mlupsLocal = static_cast<double>(cells) * kBenchSteps / tLocal / 1e6;
    std::cout << "[device_halo/bench] " << c.name << " no-comm: "
              << (tNo / kBenchSteps * 1e3) << " ms/step, " << mlupsNo << " MLUPS\n"
              << "[device_halo/bench] " << c.name << " device-local: "
              << (tLocal / kBenchSteps * 1e3) << " ms/step, " << mlupsLocal
              << " MLUPS" << std::endl;
  }
}

int main(int argc, char* argv[]) {
  const std::string mode = argc > 1 ? argv[1] : "all";
  if (mode == "all" || mode == "local") runLocal();
  if (mode == "all" || mode == "lifetime") runLifetime();
  if (mode == "bench") {
    runBenchLocal();
    runBenchLocalBig();
  }
  return flbtest::summary("device_halo");
}
