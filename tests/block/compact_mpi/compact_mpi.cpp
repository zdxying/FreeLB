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

// compact_mpi.cpp
// Two-rank compact-path smoke test: InitVoxelMap prunes the communicators, the
// lattice plan is stamped with the resulting geometry generation, and the
// compact iteration visits exactly the active cells on each rank.

#include <cstddef>
#include <cstdint>

#include "freelb.h"
#include "freelb.hh"
#include "../../test_util.h"

using T = FLOAT;
using LatSet = D2Q9<T>;

int Thread_Num = 1;

static constexpr std::uint8_t VoidFlag = std::uint8_t(1);
static constexpr std::uint8_t ActiveFlag = std::uint8_t(2);

struct CountDynamics {
  static inline std::size_t count = 0;

  template <typename CELL>
  static void Execute(std::uint8_t, CELL&) {
    ++count;
  }
};

int main(int argc, char* argv[]) {
  mpi().init(&argc, &argv);
  MPI_DEBUG_WAIT;

  constexpr int Ni = 32;
  constexpr int Nj = 32;
  const AABB<T, 2> cavity(Vector<T, 2>{}, Vector<T, 2>{T(Ni), T(Nj)});

  BlockGeometryHelper2D<T> helper(Ni, Nj, cavity, T(1), 8, 2, 1);
  helper.CreateBlocks(2, 2);
  helper.LoadBalancing(mpi().getSize());
  BlockGeometry2D<T> geo(helper);

  BlockFieldManager<FLAG, T, 2> FlagFM(geo, VoidFlag);
  FlagFM.forEach([&](auto& field, std::size_t id) {
    field.SetField(id, ActiveFlag);
  });

  // Remove a central slab across the block faces.  The pattern is defined in
  // global coordinates, so both sides of a shared/MPI pair agree on validity.
  for (std::size_t iblock = 0; iblock < geo.getBlocks().size(); ++iblock) {
    Block2D<T>& block = geo.getBlock(static_cast<int>(iblock));
    auto& field = FlagFM.getBlockField(static_cast<int>(iblock)).getField(0);
    for (std::size_t id = 0; id < field.size(); ++id) {
      const Vector<int, 2> loc = block.getLoc(id);
      const Vector<T, 2> vox = block.getVoxel(loc);
      if (vox[0] >= T(15) && vox[0] <= T(17)) {
        field[id] = VoidFlag;
      }
    }
  }

  const std::uint64_t generationBefore = geo.getGeometryGeneration();
  geo.InitVoxelMap(FlagFM);
  CHECK_EQ(geo.getGeometryGeneration(), generationBefore + 1);

  using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
  BaseConverter<T> conv(LatSet::cs2);
  ValuePack initValues(conv.getLatRhoInit(), Vector<T, LatSet::d>{}, T{});
  BlockLatticeManager<T, LatSet, FIELDS> lattice(geo, initValues, conv);

  // Build the full MPI plan after the map exists; the generation stamp must
  // accept it.  The plan itself is exercised by the existing comm suite.
  lattice.NormalFullCommunicate();

  CountDynamics::count = 0;
  lattice.ApplyCellDynamics<CountDynamics>(FlagFM);

  std::size_t expected = 0;
  for (std::size_t iblock = 0; iblock < geo.getBlocks().size(); ++iblock) {
    const auto& field = FlagFM.getBlockField(static_cast<int>(iblock)).getField(0);
    for (std::size_t id = 0; id < field.size(); ++id) {
      if (field[id] != VoidFlag) ++expected;
    }
  }
  CHECK_EQ(CountDynamics::count, expected);

  unsigned long long localCount = CountDynamics::count;
  unsigned long long localExpected = expected;
  unsigned long long globalCount = 0;
  unsigned long long globalExpected = 0;
  MPI_Allreduce(&localCount, &globalCount, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM,
                MPI_COMM_WORLD);
  MPI_Allreduce(&localExpected, &globalExpected, 1, MPI_UNSIGNED_LONG_LONG,
                MPI_SUM, MPI_COMM_WORLD);
  CHECK_EQ(globalCount, globalExpected);

  if (mpi().getRank() == 0) {
    std::cout << "[block/compact_mpi] ranks " << mpi().getSize()
              << ", active cells " << globalCount
              << ", geometry generation " << geo.getGeometryGeneration()
              << std::endl;
  }

  return flbtest::summary("block/compact_mpi");
}
