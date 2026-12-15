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

// checkpoint_multi.cu
//
// Same-rank multi-block checkpoint/restart on one GPU.  The geometry is a 2 x 2
// block grid, stepped through CuDevMultiBlockStep; the checkpoint must round-
// trip every block bit-identically, not just block 0.

#include <array>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "freelb.h"
#include "freelb.hh"
#include "../../test_util.h"
#include "utils/field_checksum.h"

using T = float;
using LatSet = D2Q9<T>;

static constexpr std::uint8_t VoidFlag = std::uint8_t(1);
static constexpr std::uint8_t AABBFlag = std::uint8_t(2);
static constexpr std::uint8_t BouncebackFlag = std::uint8_t(4);
static constexpr std::uint8_t BBMovingWallFlag = std::uint8_t(8);
static constexpr int kBlocksX = 2;
static constexpr int kBlocksY = 2;
static constexpr int kPre = 80;
static constexpr int kPost = 40;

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
  using BulkTask =
    tmp::Key_TypePair<AABBFlag, collision::BGK<moment::rhoU<CELL>, equilibrium::SecondOrder<CELL>>>;
  using BBTask = tmp::Key_TypePair<BouncebackFlag, collision::BounceBack<CELL>>;
  using BBMVTask = tmp::Key_TypePair<BBMovingWallFlag, collision::BounceBackMovingWall<CELL>>;
  using TaskCollection = tmp::TupleWrapper<BulkTask, BBTask, BBMVTask>;
  using NSTask = tmp::TaskSelector<TaskCollection, std::uint8_t, CELL>;
  BlockLatticeManager<T, LatSet, FIELDS>* Lattice;

  Sim(int Ni, int Nj)
      : cavity(Vector<T, 2>{}, Vector<T, 2>{T(Ni), T(Nj)}),
        toplid(T(1), T((Nj - 1)), T(Ni - 1), T(Nj)),
        GeoHelper(Ni, Nj, cavity, T(1), 24),
        Geo(nullptr),
        FlagFM(nullptr),
        Conv(LatSet::cs2),
        Lattice(nullptr) {
    GeoHelper.CreateBlocks(kBlocksX, kBlocksY);
    GeoHelper.LoadBalancing(1);
    Geo = new BlockGeometry2D<T>(GeoHelper);
    FlagFM = new BlockFieldManager<FLAG, T, LatSet::d>(*Geo, VoidFlag);

    Conv.ConvertFromRT(T(1), T(0.56), T(0.001), T(Ni), T(0.1), T(0.02));
    FlagFM->forEach(cavity,
                    [&](FLAG& field, std::size_t id) { field.SetField(id, AABBFlag); });
    FlagFM->template SetupBoundary<LatSet>(cavity, BouncebackFlag);
    FlagFM->forEach(toplid, [&](FLAG& field, std::size_t id) {
      if (util::isFlag(field.get(id), BouncebackFlag))
        field.SetField(id, BBMovingWallFlag);
    });

    ValuePack<T, Vector<T, LatSet::d>, T> initValues(T(1), Vector<T, LatSet::d>{}, T{});
    initValues =
      ValuePack<T, Vector<T, LatSet::d>, T>(Conv.getLatRhoInit(), Vector<T, LatSet::d>{}, T{});
    Lattice = new BlockLatticeManager<T, LatSet, FIELDS>(*Geo, initValues, Conv);
    const Vector<T, LatSet::d> LatU_Wall = Conv.getLatticeU(Vector<T, 2>{T(0.1), T(0)});
    Lattice->getField<VELOCITY<T, LatSet::d>>().forEach(
      toplid, *FlagFM, BBMovingWallFlag,
      [&](auto& field, std::size_t id) { field.SetField(id, LatU_Wall); });

    FlagFM->copyToDevice();
    Lattice->getField<POP<T, LatSet::q>>().copyToDevice();
    Lattice->getField<RHO<T>>().copyToDevice();
    Lattice->getField<VELOCITY<T, LatSet::d>>().copyToDevice();
  }

  ~Sim() {
    delete Lattice;
    delete FlagFM;
    delete Geo;
  }

  void step() {
    Lattice->template CuDevMultiBlockStep<NSTask, CELL>(*FlagFM);
  }

  std::vector<std::array<double, 3>> hostPopChecksums() {
    Lattice->getField<POP<T, LatSet::q>>().copyToHost();
    std::vector<std::array<double, 3>> out;
    for (auto& bl : Lattice->getBlockLats()) {
      auto& popf = bl.template getField<POP<T, LatSet::q>>();
      out.push_back(frelb_diag::PopChecksumHost(popf, popf.getField(0).size(),
                                                LatSet::q));
    }
    return out;
  }
};

int main() {
  const std::string dir = "./ckpt";
  if (std::system(("rm -rf " + dir).c_str()) != 0) CHECK(false);
  const int kRun = kPre + kPost;

  // A: uninterrupted run.
  Sim simA(48, 48);
  for (int i = 0; i < kPre; ++i) simA.step();
  flbckpt::write(dir, kPre, *simA.Lattice, *simA.FlagFM);
  for (int i = kPre; i < kRun; ++i) simA.step();
  CHECK(cudaDeviceSynchronize() == cudaSuccess);
  const auto cA = simA.hostPopChecksums();
  CHECK_EQ(cA.size(), static_cast<std::size_t>(kBlocksX * kBlocksY));

  // B: stop, checkpoint, resume.
  Sim simB(48, 48);
  for (int i = 0; i < kPre; ++i) simB.step();
  flbckpt::write(dir, kPre, *simB.Lattice, *simB.FlagFM);
  CHECK(flbckpt::checkCompatible(dir, -1, *simB.Lattice, *simB.FlagFM));
  CHECK_EQ(flbckpt::read(dir, -1, *simB.Lattice, *simB.FlagFM),
           static_cast<std::int64_t>(kPre));
  for (int i = kPre; i < kRun; ++i) simB.step();
  CHECK(cudaDeviceSynchronize() == cudaSuccess);
  const auto cB = simB.hostPopChecksums();
  CHECK_EQ(cB.size(), cA.size());

  for (std::size_t b = 0; b < cA.size(); ++b) {
    CHECK_EQ(cA[b][0], cB[b][0]);
    CHECK_EQ(cA[b][1], cB[b][1]);
    CHECK_EQ(cA[b][2], cB[b][2]);
  }

  return flbtest::summary("checkpoint_cuda_multi");
}
