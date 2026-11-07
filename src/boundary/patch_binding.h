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

// patch_binding.h
// Binds the geometry record's boundary patches to the application's task flags:
// each PatchKind maps to one flag bit and the patch cells are OR-ed into the
// flag field.  Task dispatch and the flag-driven boundary managers then select
// those cells without an AABB painted per case.
//
// A kind without a mapping is counted (unmappedPatches/unmappedCells), never
// silently skipped: the caller decides whether that is an error for its setup.

#pragma once

#include <cstddef>
#include <cstdint>
#include <unordered_map>

#include "geometry/voxel_geometry.h"
#include "utils/util.h"

namespace flbbc {

// one flag bit per patch kind; 0 means "this kind has no boundary condition"
struct PatchFlagMap {
  std::uint8_t wall = 0;
  std::uint8_t inlet = 0;
  std::uint8_t outlet = 0;
  std::uint8_t symmetry = 0;
};

struct PatchBindStats {
  std::size_t wall = 0;
  std::size_t inlet = 0;
  std::size_t outlet = 0;
  std::size_t symmetry = 0;
  // a patch whose kind has no flag in the map
  std::size_t unmappedPatches = 0;
  std::size_t unmappedCells = 0;
};

// OR the patch flags into every domain cell that the record maps to a patch
// cell.  The field manager must still be in sync with the record (the same
// geometry used by writeVoxelFlags); the mapping is by position, so halos are
// painted too and only cells carrying domainFlag are touched.
template <typename T, typename FieldM>
PatchBindStats bindPatches(const flbgeo::VoxelGeometry<T>& record, FieldM& flags,
                           const PatchFlagMap& map, std::uint8_t domainFlag) {
  PatchBindStats stats;
  std::unordered_map<std::size_t, std::uint8_t> bitByCell;  // record id -> bits
  for (std::size_t p = 0; p < record.getPatchCount(); ++p) {
    const flbgeo::BoundaryPatch& patch = record.getPatch(p);
    std::uint8_t bit = 0;
    std::size_t* count = nullptr;
    switch (patch.Kind) {
      case flbgeo::PatchKind::Wall:
        bit = map.wall;
        count = &stats.wall;
        break;
      case flbgeo::PatchKind::Inlet:
        bit = map.inlet;
        count = &stats.inlet;
        break;
      case flbgeo::PatchKind::Outlet:
        bit = map.outlet;
        count = &stats.outlet;
        break;
      case flbgeo::PatchKind::Symmetry:
        bit = map.symmetry;
        count = &stats.symmetry;
        break;
    }
    if (bit == 0) {
      ++stats.unmappedPatches;
      stats.unmappedCells += patch.Cells.size();
      continue;
    }
    *count += patch.Cells.size();
    for (std::size_t id : patch.Cells) {
      std::uint8_t& bits = bitByCell[id];
      bits = static_cast<std::uint8_t>(bits | bit);
    }
  }
  if (bitByCell.empty()) return stats;

  flags.forEach([&](auto& bf, std::size_t id) {
    const std::size_t rec = record.findCellId(bf.getBlock().getLoc_t(id));
    if (rec == flbgeo::kInvalidCell) return;
    const auto it = bitByCell.find(rec);
    if (it == bitByCell.end()) return;
    const std::uint8_t flag = bf.getField(0)[id];
    if (!util::isFlag(flag, domainFlag)) return;
    bf.SetField(id, static_cast<std::uint8_t>(flag | it->second));
  });
  return stats;
}

}  // namespace flbbc
