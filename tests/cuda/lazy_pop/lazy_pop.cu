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

// lazy_pop.cu
//
// LazyRegPop correctness: the lazy register cache must produce bit-identical
// results to eager RegPop (and DirectPop where the loop path supports it), and
// the flag-less kernel entry point must activate the cache itself.

#include <array>
#include <cstdlib>
#include <iostream>
#include <vector>

#include "freelb.h"
#include "freelb.hh"
#include "../../test_util.h"
#include "utils/field_checksum.h"

using T = float;
using LatSet = D2Q9<T>;

static constexpr std::uint8_t VoidFlag = 1;
static constexpr std::uint8_t AABBFlag = 2;
static constexpr std::uint8_t BouncebackFlag = 4;
static constexpr std::uint8_t BBMovingWallFlag = 8;
static constexpr int kNi = 64;
static constexpr int kNj = 64;
static constexpr int kSteps = 40;

using Checksums = std::vector<std::array<double, 3>>;

template <typename CELL>
struct Sim {
  using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
  using cudevFIELDS = typename ExtractCudevFieldPack<FIELDS>::cudev_pack;
  using PopStore = PopStorage<T>;
  using Bulk =
    collision::BGK<moment::rhoU<CELL>, equilibrium::SecondOrder<CELL>>;
  // The flag-less kernel does not run a selector; wrap the dynamics so the
  // kernel's CellType check is satisfied while it still exercises activate().
  struct DirectBulk {
    using CellType = CELL;
    __any__ static void apply(CELL& cell) { Bulk::apply(cell); }
  };
  using BulkTask = tmp::Key_TypePair<AABBFlag, Bulk>;
  using BBTask = tmp::Key_TypePair<BouncebackFlag, collision::BounceBack<CELL>>;
  using BBMVTask =
    tmp::Key_TypePair<BBMovingWallFlag, collision::BounceBackMovingWall<CELL>>;
  using TaskCollection = tmp::TupleWrapper<BulkTask, BBTask, BBMVTask>;
  using NSTask = tmp::TaskSelector<TaskCollection, std::uint8_t, CELL>;

  AABB<T, 2> cavity;
  AABB<T, 2> toplid;
  BlockGeometryHelper2D<T> GeoHelper;
  BlockGeometry2D<T>* Geo;
  BlockFieldManager<FLAG, T, LatSet::d>* FlagFM;
  BaseConverter<T> Conv;
  BlockLatticeManager<T, LatSet, FIELDS>* Lattice;

  Sim()
      : cavity(Vector<T, 2>{}, Vector<T, 2>{T(kNi), T(kNj)}),
        toplid(T(1), T(kNj - 1), T(kNi - 1), T(kNj)),
        GeoHelper(kNi, kNj, cavity, T(1), 20),
        Geo(nullptr),
        FlagFM(nullptr),
        Conv(LatSet::cs2),
        Lattice(nullptr) {
    GeoHelper.CreateBlocks(2, 2);
    GeoHelper.LoadBalancing(1);
    Geo = new BlockGeometry2D<T>(GeoHelper);

    Conv.ConvertFromRT(T(1), T(0.56), T(0.001), T(kNi), T(0.1), T(0.02));
    FlagFM = new BlockFieldManager<FLAG, T, LatSet::d>(*Geo, VoidFlag);
    FlagFM->forEach(cavity,
                    [&](FLAG& field, std::size_t id) { field.SetField(id, AABBFlag); });
    FlagFM->template SetupBoundary<LatSet>(cavity, BouncebackFlag);
    FlagFM->forEach(toplid, [&](FLAG& field, std::size_t id) {
      if (util::isFlag(field.get(id), BouncebackFlag))
        field.SetField(id, BBMovingWallFlag);
    });

    ValuePack<T, Vector<T, LatSet::d>, T> initValues(
      T(1), Vector<T, LatSet::d>{}, T{});
    initValues = ValuePack<T, Vector<T, LatSet::d>, T>(
      Conv.getLatRhoInit(), Vector<T, LatSet::d>{}, T{});
    Lattice = new BlockLatticeManager<T, LatSet, FIELDS>(*Geo, initValues, Conv);
    const Vector<T, LatSet::d> LatU_Wall =
      Conv.getLatticeU(Vector<T, 2>{T(0.1), T(0)});
    Lattice->getField<VELOCITY<T, LatSet::d>>().forEach(
      toplid, *FlagFM, BBMovingWallFlag,
      [&](auto& field, std::size_t id) { field.SetField(id, LatU_Wall); });
    upload();
  }

  ~Sim() {
    delete Lattice;
    delete FlagFM;
    delete Geo;
  }

  void upload() {
    // Give every field a slightly non-uniform start, then push the mirrors.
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

  void step() {
    Lattice->template CuDevMultiBlockStep<NSTask, CELL>(*FlagFM);
  }

  // The flag-less kernel entry: it must activate a lazy cache itself.
  void applyBulkAll() {
    Lattice->getBlockLat(0).template CuDevApplyCellDynamics<DirectBulk, CELL>();
  }

  static void checkLaunch(const char* where) {
    cudaError_t err = cudaGetLastError();
    if (err != cudaSuccess) {
      std::cerr << "[lazy_pop] " << where << ": " << cudaGetErrorString(err)
                << std::endl;
      std::exit(1);
    }
  }

  void sync(const char* where) {
    cudaError_t err = cudaDeviceSynchronize();
    if (err != cudaSuccess) {
      std::cerr << "[lazy_pop] " << where << ": " << cudaGetErrorString(err)
                << std::endl;
      std::exit(1);
    }
  }

  Checksums checksums() {
    for (auto& bl : Lattice->getBlockLats()) {
      bl.template getField<POP<T, LatSet::q>>().copyToHost();
    }
    Checksums out;
    for (auto& bl : Lattice->getBlockLats()) {
      auto& popf = bl.template getField<POP<T, LatSet::q>>();
      out.push_back(frelb_diag::PopChecksumHost(
        popf, popf.getField(0).size(), LatSet::q));
    }
    return out;
  }
};

static void compareChecksums(const Checksums& ref, const Checksums& got,
                             const char* tag) {
  CHECK_EQ(got.size(), ref.size());
  for (std::size_t b = 0; b < ref.size() && b < got.size(); ++b) {
    CHECK_EQ(got[b][0], ref[b][0]);
    CHECK_EQ(got[b][1], ref[b][1]);
    CHECK_EQ(got[b][2], ref[b][2]);
  }
  if (flbtest::failures() == 0) {
    std::cout << "[lazy_pop] " << tag << ": " << got.size()
              << " blocks bit-identical" << std::endl;
  }
}

template <typename CELL>
static Checksums runSteps() {
  Sim<CELL> sim;
  // There must be void/unmatched cells for the lazy skip to be exercised.
  std::size_t voids = 0;
  sim.FlagFM->forEach([&](auto& field, std::size_t id) {
    if (util::isFlag(field.get(id), VoidFlag)) ++voids;
  });
  CHECK(voids > 0);
  for (int s = 0; s < kSteps; ++s) sim.step();
  Sim<CELL>::checkLaunch("CuDevMultiBlockStep");
  sim.sync("step");
  return sim.checksums();
}

template <typename CELL>
static Checksums runNoFlagKernel() {
  Sim<CELL> sim;
  sim.applyBulkAll();
  Sim<CELL>::checkLaunch("CuDevApplyCellDynamics");
  sim.sync("no-flag kernel");
  return sim.checksums();
}

int main() {
  using DirectCELL = cudev::Cell<T, LatSet, typename ExtractCudevFieldPack<
    TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>>::cudev_pack>;
  using RegCELL = cudev::RegCell<T, LatSet, typename ExtractCudevFieldPack<
    TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>>::cudev_pack>;
  using LazyCELL = cudev::LazyRegCell<T, LatSet, typename ExtractCudevFieldPack<
    TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>>::cudev_pack>;

  const Checksums reg = runSteps<RegCELL>();
  const Checksums lazy = runSteps<LazyCELL>();
  compareChecksums(reg, lazy, "selector Reg vs Lazy");
#ifndef FREELB_POP_FP16
  const Checksums direct = runSteps<DirectCELL>();
  compareChecksums(direct, lazy, "selector Direct vs Lazy");
#endif

  const Checksums regNoFlag = runNoFlagKernel<RegCELL>();
  const Checksums lazyNoFlag = runNoFlagKernel<LazyCELL>();
  compareChecksums(regNoFlag, lazyNoFlag, "no-flag kernel Reg vs Lazy");

  return flbtest::summary("cuda/lazy_pop");
}
