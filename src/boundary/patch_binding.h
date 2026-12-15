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
// Overlapping patches are still combined as before, but the stats now report
// them (duplicateCells) and report distinct flags combined on one cell
// (flagConflicts).

#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <unordered_map>
#include <utility>
#include <vector>

#include "boundary/boundary_spec.h"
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
  // band cells that do not touch a non-Domain cell: they belong to the narrow
  // band but are not wall cells, so no BC flag is painted on them
  std::size_t interiorCells = 0;
  // cells selected by more than one patch (their flags are OR-ed as before)
  std::size_t duplicateCells = 0;
  // cells on which overlapping patches supplied distinct flags
  std::size_t flagConflicts = 0;
};

inline constexpr BoundaryKind boundaryKindOf(flbgeo::PatchKind kind) noexcept {
  switch (kind) {
    case flbgeo::PatchKind::Wall:
      return BoundaryKind::Wall;
    case flbgeo::PatchKind::Inlet:
      return BoundaryKind::Inlet;
    case flbgeo::PatchKind::Outlet:
      return BoundaryKind::Outlet;
    case flbgeo::PatchKind::Symmetry:
      return BoundaryKind::Symmetry;
  }
  return BoundaryKind::Other;
}

// A record cell is a boundary cell when at least one axis neighbour is not
// Domain (solid, outside, or beyond the grid).  The narrow band is wider than
// one cell, so a patch also contains cells that are not adjacent to the wall;
// painting a wall task on those would put a wall inside the fluid.
template <typename T>
bool isBoundaryCell(const flbgeo::VoxelGeometry<T>& record, std::size_t id) {
  const Vector<int, 3> loc = record.getLoc(id);
  const int dims[3] = {record.getNx(), record.getNy(), record.getNz()};
  for (int axis = 0; axis < 3; ++axis) {
    for (int sign = -1; sign <= 1; sign += 2) {
      Vector<int, 3> nloc = loc;
      nloc[axis] += sign;
      if (nloc[axis] < 0 || nloc[axis] >= dims[axis]) return true;
      if (!record.isDomain(record.getIndex(nloc))) return true;
    }
  }
  return false;
}

// One rule of the extensible patch binding.  An empty entity matches every
// entity of that kind; an entity-specific rule takes precedence.  The
// descriptor is metadata for schedule/backend checks and is not consumed by
// bindPatches.
struct PatchRule {
  flbgeo::PatchKind kind{flbgeo::PatchKind::Wall};
  std::optional<std::uint16_t> entity;
  std::uint8_t flag{0};
  BoundaryDescriptor descriptor{};
};

class PatchBinding {
 public:
  void add(PatchRule rule) { _rules.push_back(std::move(rule)); }

  const std::vector<PatchRule>& rules() const { return _rules; }

  // Entity-specific rules win over wildcard rules of the same kind; within one
  // specificity the first added rule wins.
  const PatchRule* find(flbgeo::PatchKind kind, std::uint16_t entity) const {
    const PatchRule* wildcard = nullptr;
    for (const PatchRule& rule : _rules) {
      if (rule.kind != kind) continue;
      if (rule.entity.has_value() && *rule.entity == entity) return &rule;
      if (!rule.entity.has_value() && wildcard == nullptr) wildcard = &rule;
    }
    return wildcard;
  }

 private:
  std::vector<PatchRule> _rules;
};

namespace detail {

template <typename T, typename FieldM, typename Resolve>
PatchBindStats bindPatchesImpl(const flbgeo::VoxelGeometry<T>& record,
                               FieldM& flags, std::uint8_t domainFlag,
                               std::uint8_t skipFlag, Resolve&& resolve) {
  PatchBindStats stats;
  struct CellClaim {
    std::uint8_t bits = 0;
    std::uint8_t first = 0;
    std::size_t claims = 0;
    bool hasFirst = false;
    bool conflict = false;
  };
  std::unordered_map<std::size_t, CellClaim> claims;  // record id -> claim
  for (std::size_t p = 0; p < record.getPatchCount(); ++p) {
    const flbgeo::BoundaryPatch& patch = record.getPatch(p);
    const std::uint8_t bit = resolve(patch);
    std::size_t* count = nullptr;
    switch (patch.Kind) {
      case flbgeo::PatchKind::Wall:
        count = &stats.wall;
        break;
      case flbgeo::PatchKind::Inlet:
        count = &stats.inlet;
        break;
      case flbgeo::PatchKind::Outlet:
        count = &stats.outlet;
        break;
      case flbgeo::PatchKind::Symmetry:
        count = &stats.symmetry;
        break;
    }
    if (bit == 0 || count == nullptr) {
      ++stats.unmappedPatches;
      stats.unmappedCells += patch.Cells.size();
      continue;
    }
    for (std::size_t id : patch.Cells) {
      if (!isBoundaryCell(record, id)) {
        ++stats.interiorCells;
        continue;
      }
      ++(*count);
      CellClaim& claim = claims[id];
      ++claim.claims;
      if (!claim.hasFirst) {
        claim.first = bit;
        claim.hasFirst = true;
      } else if (claim.first != bit) {
        claim.conflict = true;
      }
      claim.bits = static_cast<std::uint8_t>(claim.bits | bit);
    }
  }
  if (claims.empty()) return stats;

  for (const auto& entry : claims) {
    if (entry.second.claims > 1) ++stats.duplicateCells;
    if (entry.second.conflict) ++stats.flagConflicts;
  }

  flags.forEach([&](auto& bf, std::size_t id) {
    const std::size_t rec = record.findCellId(bf.getBlock().getLoc_t(id));
    if (rec == flbgeo::kInvalidCell) return;
    const auto it = claims.find(rec);
    if (it == claims.end()) return;
    const std::uint8_t flag = bf.getField(0)[id];
    if (!util::isFlag(flag, domainFlag)) return;
    if (skipFlag != 0 && util::isFlag(flag, skipFlag)) return;
    // replace, not OR with the live cell flag: a boundary flag is its own task
    // key, as in the existing AABB-painted cases; skipFlag keeps e.g. a
    // periodic face intact
    bf.SetField(id, it->second.bits);
  });
  return stats;
}

}  // namespace detail

// OR the patch flags into every domain cell that the record maps to a patch
// cell.  `byEntity` (optional) overrides the kind mapping for one entity: two
// Wall patches can then drive different tasks (e.g. a static and a moving
// wall), which the kind alone cannot express.  The field manager must still be
// in sync with the record (the same geometry used by writeVoxelFlags); the
// mapping is by position, so halos are painted too and only cells carrying
// domainFlag are touched.
template <typename T, typename FieldM>
PatchBindStats bindPatches(
  const flbgeo::VoxelGeometry<T>& record, FieldM& flags,
  const PatchFlagMap& map, std::uint8_t domainFlag,
  const std::unordered_map<std::uint16_t, std::uint8_t>* byEntity = nullptr,
  std::uint8_t skipFlag = 0) {
  return detail::bindPatchesImpl(
    record, flags, domainFlag, skipFlag,
    [&](const flbgeo::BoundaryPatch& patch) -> std::uint8_t {
      std::uint8_t bit = 0;
      switch (patch.Kind) {
        case flbgeo::PatchKind::Wall:
          bit = map.wall;
          break;
        case flbgeo::PatchKind::Inlet:
          bit = map.inlet;
          break;
        case flbgeo::PatchKind::Outlet:
          bit = map.outlet;
          break;
        case flbgeo::PatchKind::Symmetry:
          bit = map.symmetry;
          break;
      }
      if (byEntity != nullptr) {
        const auto overrideIt = byEntity->find(patch.Entity);
        if (overrideIt != byEntity->end()) bit = overrideIt->second;
      }
      return bit;
    });
}

// Rule-table form of the same binding.  Existing PatchFlagMap callers keep
// their signature; new callers can attach a BoundaryDescriptor per rule and
// choose per-entity rules without constructing a separate override map.
template <typename T, typename FieldM>
PatchBindStats bindPatches(
  const flbgeo::VoxelGeometry<T>& record, FieldM& flags,
  const PatchBinding& binding, std::uint8_t domainFlag,
  std::uint8_t skipFlag = 0) {
  return detail::bindPatchesImpl(
    record, flags, domainFlag, skipFlag,
    [&](const flbgeo::BoundaryPatch& patch) -> std::uint8_t {
      const PatchRule* rule = binding.find(patch.Kind, patch.Entity);
      return rule == nullptr ? std::uint8_t{0} : rule->flag;
    });
}

}  // namespace flbbc
