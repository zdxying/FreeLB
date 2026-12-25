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

// rcb_assign.cpp
//
// RCB block-to-rank assignment: partition and exchange correctness.
//
// LoadBalancing(np, true) assigns the existing blocks by recursive coordinate
// bisection instead of greedy cell-count filling.  It changes ownership and the
// per-peer wire order (CommGroup::LocalOrder), but must not change any cell
// value: every block's field after the same steps must be bit-identical to the
// greedy assignment on the same rank count.
//
// Also checks flbgeo::rcbAssignBlocks() directly for rank counts that are not
// powers of two: every block id must appear exactly once in the partition.
//
// Built with mpic++ and launched on 4 ranks by tests/run_tests.sh (MPI_RANKS).

#include <algorithm>
#include <cstdio>
#include <map>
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

static constexpr int Ni = 60;
static constexpr int Nj = 60;
static constexpr int Bx = 6;
static constexpr int By = 6;
static constexpr int Steps = 10;

using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
using CELL = Cell<T, LatSet, FIELDS>;
using BulkTask =
  tmp::Key_TypePair<AABBFlag, collision::BGK<moment::rhoU<CELL>, equilibrium::SecondOrder<CELL>>>;
using BBTask = tmp::Key_TypePair<BouncebackFlag, collision::BounceBack<CELL>>;
using BBMVTask = tmp::Key_TypePair<BBMovingWallFlag, collision::BounceBackMovingWall<CELL>>;
using TaskCollection = tmp::TupleWrapper<BulkTask, BBTask, BBMVTask>;
using NSTask = tmp::TaskSelector<TaskCollection, std::uint8_t, CELL>;

struct Sim {
  AABB<T, 2> cavity;
  AABB<T, 2> toplid;
  BlockGeometryHelper2D<T> GeoHelper;
  BlockGeometry2D<T>* Geo;
  BlockFieldManager<FLAG, T, LatSet::d>* FlagFM;
  BaseConverter<T> Conv;
  BlockLatticeManager<T, LatSet, FIELDS>* Lattice;

  Sim(bool rcb)
      : cavity(Vector<T, 2>{}, Vector<T, 2>{T(Ni), T(Nj)}),
        toplid(T(1), T(Nj - 1), T(Ni - 1), T(Nj)),
        GeoHelper(Ni, Nj, cavity, T(1), 20),
        Geo(nullptr),
        FlagFM(nullptr),
        Conv(LatSet::cs2),
        Lattice(nullptr) {
    GeoHelper.CreateBlocks(Bx, By);
    GeoHelper.LoadBalancing(mpi().getSize(), rcb);
    Geo = new BlockGeometry2D<T>(GeoHelper);
    Conv.ConvertFromRT(T(1), T(0.56), T(0.001), T(Ni), T(0.1), T(0.02));
    FlagFM = new BlockFieldManager<FLAG, T, LatSet::d>(*Geo, VoidFlag);
    FlagFM->forEach(cavity,
                    [&](FLAG& field, std::size_t id) { field.SetField(id, AABBFlag); });
    FlagFM->template SetupBoundary<LatSet>(cavity, BouncebackFlag);
    FlagFM->forEach(toplid, [&](FLAG& field, std::size_t id) {
      if (util::isFlag(field.get(id), BouncebackFlag)) field.SetField(id, BBMovingWallFlag);
    });
    ValuePack<T, Vector<T, LatSet::d>, T> initValues(Conv.getLatRhoInit(),
                                                    Vector<T, LatSet::d>{}, T{});
    Lattice = new BlockLatticeManager<T, LatSet, FIELDS>(*Geo, initValues, Conv);
    Vector<T, LatSet::d> LatU_Wall = Conv.getLatticeU(Vector<T, 2>{T(0.1), T(0)});
    Lattice->getField<VELOCITY<T, LatSet::d>>().forEach(
      toplid, *FlagFM, BBMovingWallFlag,
      [&](auto& field, std::size_t id) { field.SetField(id, LatU_Wall); });
    for (int s = 0; s < Steps; ++s) {
      Lattice->Stream();
      Lattice->template ApplyCellDynamics<NSTask>(*FlagFM);
      Lattice->NormalFullCommunicate();
    }
  }

  ~Sim() {
    delete Lattice;
    delete FlagFM;
    delete Geo;
  }

  // One checksum pair per global block id; zero on ranks that do not own it.
  std::vector<double> blockChecksums() const {
    std::vector<double> local(2 * Bx * By, 0.0);
    for (const auto& bl : Lattice->getBlockLats()) {
      const int id = bl.getBlock().getBlockId();
      CHECK(id >= 0 && id < Bx * By);
      if (id < 0 || id >= Bx * By) continue;
      double sum = 0.0;
      double sumsq = 0.0;
      for (unsigned int q = 0; q < LatSet::q; ++q) {
        const auto& arr = bl.template getField<POP<T, LatSet::q>>().getField(q);
        for (std::size_t i = 0; i < arr.size(); ++i) {
          const double v = static_cast<double>(arr[i]);
          sum += v;
          sumsq += v * v;
        }
      }
      local[2 * id] = sum;
      local[2 * id + 1] = sumsq;
    }
    std::vector<double> world(local.size(), 0.0);
    MPI_Allreduce(local.data(), world.data(), static_cast<int>(local.size()),
                  MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    return world;
  }
};

static void checkPartition(BlockGeometryHelper2D<T>& helper, int ranks) {
  std::vector<std::vector<int>> index;
  flbgeo::rcbAssignBlocks(helper.getAllBasicBlocks(), ranks, index);
  CHECK_EQ(static_cast<int>(index.size()), ranks);
  std::vector<int> seen;
  std::size_t totalCells = 0;
  std::size_t maxRankCells = 0;
  std::size_t minRankCells = static_cast<std::size_t>(-1);
  std::size_t maxBlockCells = 0;
  for (const BasicBlock<T, 2>& block : helper.getAllBasicBlocks()) {
    maxBlockCells = std::max(maxBlockCells, block.getN());
  }
  for (const std::vector<int>& part : index) {
    std::size_t rankCells = 0;
    for (int id : part) {
      seen.push_back(id);
      rankCells += helper.getAllBasicBlock(static_cast<std::size_t>(id)).getN();
    }
    if (ranks <= Bx * By) CHECK(!part.empty());
    maxRankCells = std::max(maxRankCells, rankCells);
    minRankCells = std::min(minRankCells, rankCells);
    totalCells += rankCells;
  }
  std::sort(seen.begin(), seen.end());
  CHECK_EQ(static_cast<int>(seen.size()), Bx * By);
  for (int i = 0; i < Bx * By; ++i) CHECK_EQ(seen[static_cast<std::size_t>(i)], i);
  CHECK_EQ(totalCells, helper.getTotalBaseCellNum());
  CHECK(maxRankCells <= helper.getTotalBaseCellNum() / static_cast<std::size_t>(ranks) +
                          maxBlockCells);
  CHECK(maxRankCells - minRankCells <= 2 * maxBlockCells);
}

int main(int argc, char** argv) {
  mpi().init(&argc, &argv);
  const int ranks = mpi().getSize();
  CHECK(ranks >= 2);

  AABB<T, 2> cavity(Vector<T, 2>{}, Vector<T, 2>{T(Ni), T(Nj)});
  BlockGeometryHelper2D<T> helper(Ni, Nj, cavity, T(1), 20);
  helper.CreateBlocks(Bx, By);
  for (int r : {2, 3, 4, 5, 8}) checkPartition(helper, r);

  std::vector<double> greedy;
  std::vector<double> rcb;
  {
    Sim sim(false);
    greedy = sim.blockChecksums();
  }
  {
    Sim sim(true);
    rcb = sim.blockChecksums();
  }
  CHECK_EQ(greedy.size(), rcb.size());
  for (std::size_t i = 0; i < greedy.size(); ++i) {
    CHECK_EQ(greedy[i], rcb[i]);
  }

  if (mpi().getRank() == 0) {
    std::printf("[rcb_assign] ranks=%d blocks=%d checksums=%.17g/%.17g\n", ranks, Bx * By,
                greedy[0], greedy[1]);
  }
  return flbtest::summary("rcb_assign");
}
