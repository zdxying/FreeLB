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

// patch_bc.cpp -- boundary patches drive task/BC flags: two Wall patches
// (static obstacle, moving plate) written to .flbgeo.  Checks file round-trip,
// kind/entity mapping to bounce-back flags, unmapped-kind accounting,
// BoundaryDescriptor adapters and PatchBinding duplicate/conflict stats.

#include <cstddef>
#include <cstdint>
#include <iostream>
#include <unordered_map>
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
constexpr std::uint8_t MovingWallFlag = std::uint8_t(8);
constexpr std::uint8_t InletFlag = std::uint8_t(16);

using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
using CELL = Cell<T, LatSet, FIELDS>;

// task dispatch probe: counts cells whose flag carries each wall bit
struct CountWalls {
  static inline std::size_t bounceback = 0;
  static inline std::size_t moving = 0;
  template <typename CELL>
  static void Execute(std::uint8_t flag, CELL&) {
    if (util::isFlag(flag, BouncebackFlag)) ++bounceback;
    if (util::isFlag(flag, MovingWallFlag)) ++moving;
  }
};

}  // namespace

int main() {
  flbgeo::GeometryFile<T> file = flbgeo::readGeometryFile<T>("patch_bc.flbgeo");
  const flbgeo::VoxelGeometry<T>& record = file.Geometry;

  CHECK_EQ(record.getPatchCount(), std::size_t{2});
  CHECK_EQ(record.getPatch(0).Entity, std::uint16_t{2});
  CHECK_EQ(record.getPatch(1).Entity, std::uint16_t{3});
  for (std::size_t p = 0; p < 2; ++p) {
    CHECK_EQ(static_cast<int>(record.getPatch(p).Kind),
             static_cast<int>(flbgeo::PatchKind::Wall));
  }
  CHECK(!record.getPatchCells(0).empty());
  CHECK(!record.getPatchCells(1).empty());
  std::unordered_set<std::size_t> obstacleCells(record.getPatchCells(0).begin(),
                                                record.getPatchCells(0).end());
  std::unordered_set<std::size_t> plateCells(record.getPatchCells(1).begin(),
                                             record.getPatchCells(1).end());

  BlockGeometry3D<T> geo(record.getNx(), record.getNy(), record.getNz(), 1,
                         record.getDomain(), record.getVoxelSize(), 1);
  BlockFieldManager<FLAG, T, 3> flagFM(geo, VoidFlag);
  flbgeo::writeVoxelFlags(record, flagFM, BulkFlag, VoidFlag);

  // ---- kind mapping paints both; the entity override splits them ----
  flbbc::PatchFlagMap map;
  map.wall = BouncebackFlag;
  std::unordered_map<std::uint16_t, std::uint8_t> byEntity;
  byEntity[3] = MovingWallFlag;
  const flbbc::PatchBindStats stats =
    flbbc::bindPatches(record, flagFM, map, BulkFlag, &byEntity);
  CHECK(stats.wall > 0);
  CHECK_EQ(stats.unmappedPatches, std::size_t{0});
  CHECK_EQ(stats.unmappedCells, std::size_t{0});
  CHECK(stats.interiorCells > 0);

  std::size_t obstaclePainted = 0;
  std::size_t platePainted = 0;
  std::size_t wrong = 0;
  flagFM.forEach([&](auto& bf, std::size_t id) {
    const std::size_t rec = record.findCellId(bf.getBlock().getLoc_t(id));
    if (rec == flbgeo::kInvalidCell || !record.isDomain(rec)) return;
    const std::uint8_t flag = bf.getField(0)[id];
    const bool bb = util::isFlag(flag, BouncebackFlag);
    const bool moving = util::isFlag(flag, MovingWallFlag);
    if (!bb && !moving) return;  // band cells not adjacent to the wall stay bulk
    const bool isObstacle = obstacleCells.count(rec) != 0;
    const bool isPlate = plateCells.count(rec) != 0;
    if (isObstacle && bb && !moving) {
      ++obstaclePainted;
    } else if (isPlate && moving && !bb) {
      ++platePainted;
    } else {
      ++wrong;
    }
  });
  CHECK_EQ(wrong, std::size_t{0});
  CHECK_EQ(stats.wall, obstaclePainted + platePainted);
  CHECK(obstaclePainted > 0);
  CHECK(platePainted > 0);

  // ---- task dispatch sees each flag ----
  BaseConverter<T> conv(LatSet::cs2);
  conv.SimplifiedConverterFromRT(record.getNx(), T(0.1), T(0.56));
  ValuePack initValues(conv.getLatRhoInit(), Vector<T, LatSet::d>{}, T{});
  BlockLatticeManager<T, LatSet, FIELDS> lattice(geo, initValues, conv);
  std::size_t flagBounceback = 0;
  std::size_t flagMoving = 0;
  flagFM.forEach([&](auto& bf, std::size_t id) {
    const std::uint8_t flag = bf.getField(0)[id];
    if (util::isFlag(flag, BouncebackFlag)) ++flagBounceback;
    if (util::isFlag(flag, MovingWallFlag)) ++flagMoving;
  });
  CountWalls::bounceback = 0;
  CountWalls::moving = 0;
  lattice.ApplyCellDynamics<CountWalls>(flagFM);
  CHECK_EQ(CountWalls::bounceback, flagBounceback);
  CHECK_EQ(CountWalls::moving, flagMoving);

  // ---- an unmapped kind is reported, not silently dropped ----
  BlockFieldManager<FLAG, T, 3> flagFM2(geo, VoidFlag);
  flbgeo::writeVoxelFlags(record, flagFM2, BulkFlag, VoidFlag);
  flbbc::PatchFlagMap empty;
  const flbbc::PatchBindStats skipped =
    flbbc::bindPatches(record, flagFM2, empty, BulkFlag);
  CHECK_EQ(skipped.unmappedPatches, std::size_t{2});
  CHECK_EQ(skipped.unmappedCells, obstacleCells.size() + plateCells.size());
  std::size_t leaked = 0;
  flagFM2.forEach([&](auto& bf, std::size_t id) {
    const std::uint8_t flag = bf.getField(0)[id];
    if (util::isFlag(flag, BouncebackFlag) || util::isFlag(flag, MovingWallFlag)) {
      ++leaked;
    }
  });
  CHECK_EQ(leaked, std::size_t{0});

  // ---- descriptors describe local tasks vs relation/host-only managers ----
  using LatticeManager = BlockLatticeManager<T, LatSet, FIELDS>;
  using FlagManager = BlockFieldManager<FLAG, T, 3>;

  constexpr flbbc::BoundaryDescriptor cellTask =
    flbbc::describeBoundary<collision::BounceBack<CELL>>();
  CHECK(cellTask.kind == flbbc::BoundaryKind::Wall);
  CHECK(cellTask.locality == flbbc::BoundaryLocality::Cell);
  CHECK(cellTask.phase == flbbc::BoundaryPhase::InCollision);
  CHECK(flbbc::hasCapability(cellTask.capabilities,
                             flbbc::BoundaryCapabilities::Cuda));

  using FixedBlockManager = BBLikeFixedBlockBdManager<
    bounceback::normal<CELL>, LatticeManager, FlagManager>;
  constexpr flbbc::BoundaryDescriptor fixedManager =
    flbbc::describeBoundary<FixedBlockManager>();
  CHECK(fixedManager.locality == flbbc::BoundaryLocality::Cell);
  CHECK(fixedManager.phase == flbbc::BoundaryPhase::PostStream);
  CHECK(flbbc::hasCapability(fixedManager.capabilities,
                             flbbc::BoundaryCapabilities::HostOnly));
  CHECK(flbbc::hasCapability(fixedManager.capabilities,
                             flbbc::BoundaryCapabilities::Overlap));

  using PressureManager = BBLikeFixedBlockBdManager<
    bounceback::fixed_pressure<CELL>, LatticeManager, FlagManager>;
  constexpr flbbc::BoundaryDescriptor pressure =
    flbbc::describeBoundary<PressureManager>();
  CHECK(pressure.kind == flbbc::BoundaryKind::Open);
  CHECK(pressure.locality == flbbc::BoundaryLocality::Cell);
  CHECK(pressure.phase == flbbc::BoundaryPhase::PostStream);
  CHECK(flbbc::hasCapability(pressure.capabilities,
                             flbbc::BoundaryCapabilities::HostOnly));
  CHECK(flbbc::hasCapability(pressure.capabilities,
                             flbbc::BoundaryCapabilities::Overlap));

  using PeriodicManager = FixedPeriodicBoundaryManager<LatticeManager, FlagManager>;
  constexpr flbbc::BoundaryDescriptor periodic =
    flbbc::describeBoundary<PeriodicManager>();
  CHECK(periodic.kind == flbbc::BoundaryKind::Periodic);
  CHECK(periodic.locality == flbbc::BoundaryLocality::Relation);
  CHECK(periodic.phase == flbbc::BoundaryPhase::PreStream);
  CHECK(!flbbc::hasCapability(periodic.capabilities,
                              flbbc::BoundaryCapabilities::Cuda));

  using LinkManager = flbbc::InterpolatedBBManager<LatticeManager, FlagManager>;
  constexpr flbbc::BoundaryDescriptor link =
    flbbc::describeBoundary<LinkManager>();
  CHECK(link.kind == flbbc::BoundaryKind::Wall);
  CHECK(link.locality == flbbc::BoundaryLocality::Relation);
  CHECK(link.phase == flbbc::BoundaryPhase::PostStream);
  CHECK(flbbc::hasCapability(link.capabilities,
                             flbbc::BoundaryCapabilities::HostOnly));
  CHECK(flbbc::hasCapability(link.capabilities,
                             flbbc::BoundaryCapabilities::SurfaceBand));
  CHECK_EQ(static_cast<int>(flbbc::boundaryKindOf(flbgeo::PatchKind::Inlet)),
           static_cast<int>(flbbc::BoundaryKind::Inlet));

  // ---- schedule/backend compatibility and phase callbacks ----
  flbbc::BoundaryPipeline localOnly("local_only");
  localOnly.add<collision::BounceBack<CELL>>();
  flbbc::BoundaryContext plainCtx;
  CHECK(localOnly.check(plainCtx).ok);
  flbbc::BoundaryContext hiddenCtx;
  hiddenCtx.schedule = flbbc::BoundarySchedule::Hidden;
  CHECK(localOnly.check(hiddenCtx).ok);
  flbbc::BoundaryContext hiddenMpi;
  hiddenMpi.schedule = flbbc::BoundarySchedule::Hidden;
  hiddenMpi.mpi = true;
  CHECK(localOnly.check(hiddenMpi).ok);
  flbbc::BoundaryContext hiddenAmr;
  hiddenAmr.schedule = flbbc::BoundarySchedule::Hidden;
  hiddenAmr.amr = true;
  CHECK(!localOnly.check(hiddenAmr).ok);
  flbbc::BoundaryContext cudaCtx;
  cudaCtx.schedule = flbbc::BoundarySchedule::Cuda;
  CHECK(localOnly.check(cudaCtx).ok);
  flbbc::BoundaryContext mpiCtx;
  mpiCtx.mpi = true;
  CHECK(localOnly.check(mpiCtx).ok);
  flbbc::BoundaryContext amrCtx;
  amrCtx.amr = true;
  CHECK(localOnly.check(amrCtx).ok);

  flbbc::BoundaryPipeline mixed("mixed");
  mixed.add<collision::BounceBack<CELL>>();
  mixed.add<FixedPeriodicBoundaryManager<LatticeManager, FlagManager>>();
  CHECK(mixed.check(plainCtx).ok);
  CHECK(!mixed.check(hiddenCtx).ok);
  CHECK(!mixed.check(cudaCtx).ok);
  flbbc::BoundaryContext mixedMpi;
  mixedMpi.mpi = true;
  CHECK(!mixed.check(mixedMpi).ok);

  int phaseOrder = 0;
  localOnly.on(flbbc::BoundaryPhase::InCollision,
               [&]() { phaseOrder = phaseOrder * 10 + 1; });
  localOnly.on(flbbc::BoundaryPhase::PreStream,
               [&]() { phaseOrder = phaseOrder * 10 + 2; });
  localOnly.on(flbbc::BoundaryPhase::Exchange,
               [&]() { phaseOrder = phaseOrder * 10 + 3; });
  CHECK_EQ(localOnly.callbackCount(flbbc::BoundaryPhase::InCollision),
           std::size_t{1});
  localOnly.run(flbbc::BoundaryPhase::InCollision);
  localOnly.run(flbbc::BoundaryPhase::PreStream);
  localOnly.run(flbbc::BoundaryPhase::Exchange);
  CHECK_EQ(phaseOrder, 123);

  // ---- rule-table binding preserves the old map+override result ----
  flbbc::PatchBinding binding;
  {
    flbbc::PatchRule rule;
    rule.kind = flbgeo::PatchKind::Wall;
    rule.entity = std::uint16_t{2};
    rule.flag = BouncebackFlag;
    rule.descriptor = {"static_wall", flbbc::BoundaryKind::Wall,
                       flbbc::BoundaryLocality::Cell,
                       flbbc::BoundaryPhase::InCollision,
                       flbbc::BoundaryCapabilities::Cuda};
    binding.add(rule);
  }
  {
    flbbc::PatchRule rule;
    rule.kind = flbgeo::PatchKind::Wall;
    rule.entity = std::uint16_t{3};
    rule.flag = MovingWallFlag;
    rule.descriptor = {"moving_wall", flbbc::BoundaryKind::MovingWall,
                       flbbc::BoundaryLocality::Cell,
                       flbbc::BoundaryPhase::InCollision,
                       flbbc::BoundaryCapabilities::Cuda};
    binding.add(rule);
  }
  const flbbc::PatchRule* exact = binding.find(flbgeo::PatchKind::Wall, 3);
  CHECK(exact != nullptr);
  if (exact != nullptr) CHECK_EQ(exact->flag, MovingWallFlag);

  BlockFieldManager<FLAG, T, 3> flagFM3(geo, VoidFlag);
  flbgeo::writeVoxelFlags(record, flagFM3, BulkFlag, VoidFlag);
  const flbbc::PatchBindStats bindingStats =
    flbbc::bindPatches(record, flagFM3, binding, BulkFlag);
  CHECK_EQ(bindingStats.wall, stats.wall);
  CHECK_EQ(bindingStats.unmappedPatches, std::size_t{0});
  CHECK_EQ(bindingStats.duplicateCells, std::size_t{0});
  CHECK_EQ(bindingStats.flagConflicts, std::size_t{0});
  std::size_t bindingBB = 0;
  std::size_t bindingMV = 0;
  std::size_t bindingMixed = 0;
  flagFM3.forEach([&](auto& bf, std::size_t id) {
    const std::uint8_t flag = bf.getField(0)[id];
    const bool bb = util::isFlag(flag, BouncebackFlag);
    const bool mv = util::isFlag(flag, MovingWallFlag);
    if (bb && mv) {
      ++bindingMixed;
    } else if (bb) {
      ++bindingBB;
    } else if (mv) {
      ++bindingMV;
    }
  });
  CHECK_EQ(bindingMixed, std::size_t{0});
  CHECK_EQ(bindingBB, flagBounceback);
  CHECK_EQ(bindingMV, flagMoving);

  // Entity-specific rule wins over a wildcard rule of the same kind.
  flbbc::PatchBinding wildcard;
  {
    flbbc::PatchRule rule;
    rule.kind = flbgeo::PatchKind::Wall;
    rule.flag = BouncebackFlag;
    wildcard.add(rule);
  }
  {
    flbbc::PatchRule rule;
    rule.kind = flbgeo::PatchKind::Wall;
    rule.entity = std::uint16_t{3};
    rule.flag = MovingWallFlag;
    wildcard.add(rule);
  }
  const flbbc::PatchRule* wildExact = wildcard.find(flbgeo::PatchKind::Wall, 3);
  const flbbc::PatchRule* wildFallback = wildcard.find(flbgeo::PatchKind::Wall, 99);
  CHECK(wildExact != nullptr);
  CHECK(wildFallback != nullptr);
  if (wildExact != nullptr) CHECK_EQ(wildExact->flag, MovingWallFlag);
  if (wildFallback != nullptr) CHECK_EQ(wildFallback->flag, BouncebackFlag);

  // ---- overlapping patches are combined and reported ----
  const AABB<T, 3> overlapDomain(Vector<T, 3>{T(0), T(0), T(0)},
                                 Vector<T, 3>{T(6), T(6), T(6)});
  flbgeo::VoxelGeometryBuilder<T> overlapBuilder(6, 6, 6, overlapDomain, T(1),
                                                 T(1.5));
  overlapBuilder.addBox(overlapDomain, 1, 1, flbgeo::VoxelRole::Domain);
  const AABB<T, 3> solidBox(Vector<T, 3>{T(2), T(2), T(2)},
                            Vector<T, 3>{T(4), T(4), T(4)});
  overlapBuilder.addBox(solidBox, 2, 2, flbgeo::VoxelRole::Solid);
  overlapBuilder.addPatch(2, flbgeo::PatchKind::Wall, overlapDomain);
  overlapBuilder.addPatch(2, flbgeo::PatchKind::Inlet, overlapDomain);
  const flbgeo::VoxelGeometry<T> overlapRecord = overlapBuilder.build();
  BlockGeometry3D<T> overlapGeo(6, 6, 6, 1, overlapRecord.getDomain(),
                                overlapRecord.getVoxelSize(), 1);
  BlockFieldManager<FLAG, T, 3> overlapFlags(overlapGeo, VoidFlag);
  flbgeo::writeVoxelFlags(overlapRecord, overlapFlags, BulkFlag, VoidFlag);
  flbbc::PatchBinding overlapBinding;
  {
    flbbc::PatchRule rule;
    rule.kind = flbgeo::PatchKind::Wall;
    rule.entity = std::uint16_t{2};
    rule.flag = BouncebackFlag;
    overlapBinding.add(rule);
  }
  {
    flbbc::PatchRule rule;
    rule.kind = flbgeo::PatchKind::Inlet;
    rule.entity = std::uint16_t{2};
    rule.flag = InletFlag;
    overlapBinding.add(rule);
  }
  const flbbc::PatchBindStats overlapStats =
    flbbc::bindPatches(overlapRecord, overlapFlags, overlapBinding, BulkFlag);
  CHECK_EQ(overlapStats.unmappedPatches, std::size_t{0});
  CHECK(overlapStats.duplicateCells > 0);
  CHECK(overlapStats.flagConflicts > 0);

  std::cout << "[feature/patch_bc] obstacle_cells=" << obstacleCells.size()
            << " plate_cells=" << plateCells.size()
            << " bc_cells=" << flagBounceback << " moving_cells=" << flagMoving
            << " unmapped_cells=" << skipped.unmappedCells
            << " overlap_duplicates=" << overlapStats.duplicateCells
            << " overlap_conflicts=" << overlapStats.flagConflicts << std::endl;

  return flbtest::summary("feature/patch_bc");
}
