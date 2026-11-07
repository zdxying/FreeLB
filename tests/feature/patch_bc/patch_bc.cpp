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

// patch_bc.cpp
// Boundary patches now drive the task/BC flags: the recipe carries a Wall patch
// on the obstacle's band, geometry_build writes it into the .flbgeo, and the
// test binds the patch kind to a flag bit.  The checks cover:
//   - the file round-trip keeps the patch (entity, kind, cells)
//   - bindPatches paints exactly the patch cells, nothing else
//   - task dispatch sees the painted flag (a bounce-back task is selected)
//   - an unmapped kind is counted, not silently ignored and not painted

#include <cstddef>
#include <cstdint>
#include <iostream>
#include <unordered_set>

#include "freelb.h"
#include "freelb.hh"
#include "../../test_util.h"

using T = FLOAT;
using LatSet = D3Q19<T>;

namespace {

constexpr std::uint8_t VoidFlag = std::uint8_t(1);
constexpr std::uint8_t BulkFlag = std::uint8_t(2);
constexpr std::uint8_t BouncebackFlag = std::uint8_t(4);

using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;

// task dispatch probe: counts cells whose flag carries the bounce-back bit
struct CountBounceback {
  static inline std::size_t count = 0;
  template <typename CELL>
  static void Execute(std::uint8_t flag, CELL&) {
    if (util::isFlag(flag, BouncebackFlag)) ++count;
  }
};

}  // namespace

int main() {
  flbgeo::GeometryFile<T> file = flbgeo::readGeometryFile<T>("patch_bc.flbgeo");
  const flbgeo::VoxelGeometry<T>& record = file.Geometry;

  CHECK_EQ(record.getPatchCount(), std::size_t{1});
  CHECK_EQ(record.getPatch(0).Entity, std::uint16_t{2});
  CHECK_EQ(static_cast<int>(record.getPatch(0).Kind),
           static_cast<int>(flbgeo::PatchKind::Wall));
  CHECK(!record.getPatchCells(0).empty());
  const std::size_t patchCells = record.getPatchCells(0).size();
  std::unordered_set<std::size_t> patchSet(record.getPatchCells(0).begin(),
                                           record.getPatchCells(0).end());

  BlockGeometry3D<T> geo(record.getNx(), record.getNy(), record.getNz(), 1,
                         record.getDomain(), record.getVoxelSize(), 1);
  BlockFieldManager<FLAG, T, 3> flagFM(geo, VoidFlag);
  flbgeo::writeVoxelFlags(record, flagFM, BulkFlag, VoidFlag);

  // ---- map the patch kind to a task flag ----
  flbbc::PatchFlagMap map;
  map.wall = BouncebackFlag;
  const flbbc::PatchBindStats stats = flbbc::bindPatches(record, flagFM, map, BulkFlag);
  CHECK_EQ(stats.wall, patchCells);
  CHECK_EQ(stats.unmappedPatches, std::size_t{0});
  CHECK_EQ(stats.unmappedCells, std::size_t{0});

  // every patch cell that is Domain carries the bit; no other cell does
  std::size_t painted = 0;
  std::size_t wrong = 0;
  flagFM.forEach([&](auto& bf, std::size_t id) {
    const std::size_t rec = record.findCellId(bf.getBlock().getLoc_t(id));
    const bool isPatch = rec != flbgeo::kInvalidCell && patchSet.count(rec) != 0;
    const bool hasBit = util::isFlag(bf.getField(0)[id], BouncebackFlag);
    if (isPatch && record.isDomain(rec)) {
      if (hasBit) ++painted;
      else ++wrong;
    } else if (hasBit) {
      ++wrong;
    }
  });
  CHECK_EQ(wrong, std::size_t{0});
  CHECK(painted >= patchCells);

  // ---- task dispatch sees the painted flag ----
  BaseConverter<T> conv(LatSet::cs2);
  conv.SimplifiedConverterFromRT(record.getNx(), T(0.1), T(0.56));
  ValuePack initValues(conv.getLatRhoInit(), Vector<T, LatSet::d>{}, T{});
  BlockLatticeManager<T, LatSet, FIELDS> lattice(geo, initValues, conv);
  std::size_t flagCells = 0;
  flagFM.forEach([&](auto& bf, std::size_t id) {
    if (util::isFlag(bf.getField(0)[id], BouncebackFlag)) ++flagCells;
  });
  CountBounceback::count = 0;
  lattice.ApplyCellDynamics<CountBounceback>(flagFM);
  CHECK_EQ(CountBounceback::count, flagCells);

  // ---- an unmapped kind is reported, not silently dropped ----
  BlockFieldManager<FLAG, T, 3> flagFM2(geo, VoidFlag);
  flbgeo::writeVoxelFlags(record, flagFM2, BulkFlag, VoidFlag);
  flbbc::PatchFlagMap empty;
  const flbbc::PatchBindStats skipped =
    flbbc::bindPatches(record, flagFM2, empty, BulkFlag);
  CHECK_EQ(skipped.unmappedPatches, std::size_t{1});
  CHECK_EQ(skipped.unmappedCells, patchCells);
  std::size_t leaked = 0;
  flagFM2.forEach([&](auto& bf, std::size_t id) {
    if (util::isFlag(bf.getField(0)[id], BouncebackFlag)) ++leaked;
  });
  CHECK_EQ(leaked, std::size_t{0});

  std::cout << "[feature/patch_bc] patch_cells=" << patchCells
            << " painted=" << painted << " bc_cells=" << flagCells
            << " unmapped_cells=" << skipped.unmappedCells << std::endl;

  return flbtest::summary("feature/patch_bc");
}
