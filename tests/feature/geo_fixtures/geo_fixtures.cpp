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
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
 * PARTICULAR PURPOSE. See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along with FreeLB. If
 * not, see <https://www.gnu.org/licenses/>.
 *
 */

// geo_fixtures.cpp
// B3/B4 fixture family: bulk, thick-wall and thin-wall voxel records in one
// binary.  Each fixture checks its occupancy, entity/material, surface samples,
// one-block mask and fill-aware split budget; bulk also checks layout
// determinism.  They share the recipe read and the one-block baseline.

#include <cstddef>
#include <cstdint>
#include <iostream>

#include "freelb.h"
#include "freelb.hh"

#include "../../test_util.h"
#include "../../geo_decomp_util.h"

using T = FLOAT;

int Thread_Num = 1;

namespace {

using flbtest::cell;
using flbtest::DecompResult;
using flbtest::kDecompBulkFlag;
using flbtest::kDecompVoidFlag;
using flbtest::measureDecomp;

struct MaskMetrics {
  std::size_t blocks{};
  std::size_t active{};
  std::size_t owned{};
  std::size_t allocated{};
  double ownedFill{};
};

// One-block baseline: the record -> mask -> voxel-map path every fixture uses.
MaskMetrics buildOneBlockMask(const flbgeo::VoxelGeometry<T>& geometry) {
  BlockGeometry3D<T> blockgeo(32, 32, 32, 1, geometry.getDomain(),
                              geometry.getVoxelSize(), 1);
  BlockFieldManager<FLAG, T, 3> flagFM(blockgeo, kDecompVoidFlag);
  flbgeo::writeVoxelFlags(geometry, flagFM, kDecompBulkFlag, kDecompVoidFlag);
  blockgeo.InitVoxelMap(flagFM, kDecompVoidFlag);

  MaskMetrics m;
  m.blocks = blockgeo.getBlockNum();
  m.active = blockgeo.getTotalActiveCellNum(flagFM, kDecompVoidFlag);
  m.owned = blockgeo.getTotalOwnedCellNum(flagFM, kDecompVoidFlag);
  m.allocated = blockgeo.getTotalCellNum();
  m.ownedFill = m.allocated ? static_cast<double>(m.owned) / m.allocated : 0.;
  return m;
}

// A 32^3 domain with a 24^3 solid block.  The raw fluid fraction is 0.578, so
// block fill is not dominated by the thin-duct halo overhead.
void checkBulk() {
  const flbgeo::GeometryFile<T> data = flbgeo::readGeometryFile<T>("geo_bulk.flbgeo");
  const flbgeo::VoxelGeometry<T>& geometry = data.Geometry;

  CHECK_EQ(geometry.getNx(), 32);
  CHECK_EQ(geometry.getNy(), 32);
  CHECK_EQ(geometry.getNz(), 32);

  const std::size_t fluid = geometry.countRole(flbgeo::VoxelRole::Domain);
  const std::size_t solid = geometry.countRole(flbgeo::VoxelRole::Solid);
  const std::size_t center = geometry.findCellId(Vector<T, 3>{T(16), T(16), T(16)});
  CHECK_EQ(fluid + solid, geometry.size());
  CHECK_EQ(solid, geometry.countEntity(2));
  CHECK_EQ(geometry.getEntity(center), std::uint16_t{2});
  CHECK_EQ(geometry.getMaterial(center), std::uint16_t{2});
  CHECK(geometry.isSolid(center));
  CHECK(geometry.isDomain(geometry.findCellId(Vector<T, 3>{T(1.5), T(1.5), T(1.5)})));

  const double rawFill = static_cast<double>(fluid) / geometry.size();
  CHECK(rawFill > 0.55);
  CHECK(rawFill < 0.60);

  const MaskMetrics m = buildOneBlockMask(geometry);
  std::cout << "[feature/geo_fixtures] bulk domain=" << fluid << " solid=" << solid
            << " allocated=" << m.allocated << " owned=" << m.owned
            << " active=" << m.active << " raw_fill=" << rawFill
            << " owned_fill=" << m.ownedFill << " blocks=" << m.blocks << std::endl;

  CHECK_EQ(m.blocks, 1);
  CHECK_EQ(m.active, fluid);
  CHECK(m.ownedFill > 0.45);
  CHECK(m.ownedFill < 0.60);

  // The record -> helper flag field bridge is the decomposition input; it must
  // see every domain cell exactly once.
  {
    BlockGeometryHelper3D<T> bridge(32, 32, 32, geometry.getDomain(),
                                    geometry.getVoxelSize(), 8, 1, 0, false);
    bridge.getFlagField().Init(geometry, kDecompBulkFlag, kDecompVoidFlag);
    CHECK_EQ(CountActiveCells(bridge.getBaseBlock(), bridge.getFlagField(),
                              kDecompVoidFlag),
             fluid);
  }

  // B3: uniform base plus fill-aware split.  Starting at 8 blocks gives the
  // split a table to work from; max_blocks bounds the result.
  for (int maxBlocks : {8, 16, 24, 32}) {
    const DecompResult r =
      measureDecomp(geometry, 2, 2, 2, maxBlocks, T(0), false);
    std::cout << "[feature/geo_fixtures] bulk max_blocks=" << maxBlocks
              << " blocks=" << r.blocks << " allocated=" << r.allocated
              << " owned=" << r.owned << " owned_fill=" << r.fill
              << std::endl;
    CHECK_EQ(r.owned, fluid);
    CHECK(r.blocks <= static_cast<std::size_t>(maxBlocks));
    // B3 bulk budget: the 16-block result must clear the target floor, and
    // using the cap for the slab pass must not lose footprint.
    if (maxBlocks == 16) {
      CHECK(r.fill > 0.45);
      CHECK(r.fill < 0.60);
    }
    if (maxBlocks == 24) {
      CHECK(r.fill > 0.48);
    }
  }

  // The layout is a function of the geometry and the limits, not the call
  // order: two independent helpers must produce the same table.
  {
    const DecompResult a = measureDecomp(geometry, 2, 2, 2, 16, T(0));
    const DecompResult b = measureDecomp(geometry, 2, 2, 2, 16, T(0));
    CHECK(a.layout == b.layout);
  }
}

// Two 4-cell-thick plates with distinct entities and materials in a 32^3 fluid
// domain; the gap between them is fluid.
void checkThick() {
  const flbgeo::GeometryFile<T> data = flbgeo::readGeometryFile<T>("geo_thick.flbgeo");
  const flbgeo::VoxelGeometry<T>& geometry = data.Geometry;

  CHECK_EQ(geometry.getNx(), 32);
  CHECK_EQ(geometry.getNy(), 32);
  CHECK_EQ(geometry.getNz(), 32);

  const std::size_t fluid = geometry.countRole(flbgeo::VoxelRole::Domain);
  const std::size_t solid = geometry.countRole(flbgeo::VoxelRole::Solid);
  CHECK_EQ(fluid + solid, geometry.size());
  CHECK_EQ(solid, geometry.countEntity(2) + geometry.countEntity(3));
  CHECK_EQ(geometry.countEntity(2), std::size_t{4 * 16 * 16});
  CHECK_EQ(geometry.countEntity(3), std::size_t{4 * 16 * 16});

  // Each plate is four cells thick along x; the 12-cell gap is fluid.
  for (int x = 8; x < 12; ++x) {
    const std::size_t id = cell(geometry, x, 16, 16);
    CHECK(geometry.isSolid(id));
    CHECK_EQ(geometry.getEntity(id), std::uint16_t{2});
    CHECK_EQ(geometry.getMaterial(id), std::uint16_t{2});
  }
  for (int x = 12; x < 20; ++x) {
    CHECK(geometry.isDomain(cell(geometry, x, 16, 16)));
  }
  for (int x = 20; x < 24; ++x) {
    const std::size_t id = cell(geometry, x, 16, 16);
    CHECK(geometry.isSolid(id));
    CHECK_EQ(geometry.getEntity(id), std::uint16_t{3});
    CHECK_EQ(geometry.getMaterial(id), std::uint16_t{3});
  }
  CHECK(geometry.isDomain(cell(geometry, 7, 16, 16)));
  CHECK(geometry.isDomain(cell(geometry, 24, 16, 16)));

  // The band covers the fluid cells adjacent to both plates.
  CHECK(!geometry.getBandCells().empty());
  const std::size_t nearWall = cell(geometry, 7, 16, 16);
  CHECK(geometry.hasSurfaceSample(nearWall));
  CHECK_EQ(geometry.getSurfaceSample(nearWall).Entity, std::uint16_t{2});

  const MaskMetrics m = buildOneBlockMask(geometry);
  std::cout << "[feature/geo_fixtures] thick domain=" << fluid << " solid=" << solid
            << " entity2=" << geometry.countEntity(2)
            << " entity3=" << geometry.countEntity(3)
            << " allocated=" << m.allocated << " owned=" << m.owned
            << " active=" << m.active << " owned_fill=" << m.ownedFill
            << " blocks=" << m.blocks << std::endl;

  CHECK_EQ(m.active, fluid);
  CHECK(m.owned > 0);
  CHECK(m.ownedFill > 0.70);

  // Thick walls leave more fluid between blocks than the bulk shell, so the
  // split pass should keep the fill at or above the 8-block uniform baseline
  // (0.658 in the plan's baseline table) while the cap grows.
  for (int maxBlocks : {8, 16, 24}) {
    const DecompResult r = measureDecomp(geometry, 2, 2, 2, maxBlocks);
    std::cout << "[feature/geo_fixtures] thick max_blocks=" << maxBlocks
              << " blocks=" << r.blocks << " allocated=" << r.allocated
              << " owned=" << r.owned << " owned_fill=" << r.fill
              << std::endl;
    CHECK_EQ(r.owned, fluid);
    CHECK(r.blocks <= static_cast<std::size_t>(maxBlocks));
    CHECK(r.fill >= 0.65);
  }
}

// Two 1-cell-thick plates with distinct entities and materials in a 32^3 fluid
// domain.  The dense footprint is only a diagnostic here; the wall is thinner
// than the stencil.
void checkThin() {
  const flbgeo::GeometryFile<T> data = flbgeo::readGeometryFile<T>("geo_thin.flbgeo");
  const flbgeo::VoxelGeometry<T>& geometry = data.Geometry;

  CHECK_EQ(geometry.getNx(), 32);
  CHECK_EQ(geometry.getNy(), 32);
  CHECK_EQ(geometry.getNz(), 32);

  const std::size_t fluid = geometry.countRole(flbgeo::VoxelRole::Domain);
  const std::size_t solid = geometry.countRole(flbgeo::VoxelRole::Solid);
  CHECK_EQ(fluid + solid, geometry.size());
  CHECK_EQ(solid, geometry.countEntity(2) + geometry.countEntity(3));
  CHECK_EQ(geometry.countEntity(2), std::size_t{1 * 24 * 24});
  CHECK_EQ(geometry.countEntity(3), std::size_t{1 * 24 * 24});

  // Each plate is exactly one cell thick along x; the 11-cell gap is fluid.
  const std::size_t a = cell(geometry, 8, 16, 16);
  CHECK(geometry.isSolid(a));
  CHECK_EQ(geometry.getEntity(a), std::uint16_t{2});
  CHECK_EQ(geometry.getMaterial(a), std::uint16_t{2});
  CHECK(geometry.isDomain(cell(geometry, 9, 16, 16)));
  for (int x = 9; x < 20; ++x) {
    CHECK(geometry.isDomain(cell(geometry, x, 16, 16)));
  }
  const std::size_t b = cell(geometry, 20, 16, 16);
  CHECK(geometry.isSolid(b));
  CHECK_EQ(geometry.getEntity(b), std::uint16_t{3});
  CHECK_EQ(geometry.getMaterial(b), std::uint16_t{3});
  CHECK(geometry.isDomain(cell(geometry, 21, 16, 16)));
  CHECK(geometry.isDomain(cell(geometry, 7, 16, 16)));

  // The band covers fluid cells on both sides of each one-cell wall.
  CHECK(!geometry.getBandCells().empty());
  const std::size_t nearA = cell(geometry, 7, 16, 16);
  CHECK(geometry.hasSurfaceSample(nearA));
  CHECK_EQ(geometry.getSurfaceSample(nearA).Entity, std::uint16_t{2});
  const std::size_t nearB = cell(geometry, 19, 16, 16);
  CHECK(geometry.hasSurfaceSample(nearB));
  CHECK_EQ(geometry.getSurfaceSample(nearB).Entity, std::uint16_t{3});

  const MaskMetrics m = buildOneBlockMask(geometry);
  std::cout << "[feature/geo_fixtures] thin domain=" << fluid << " solid=" << solid
            << " entity2=" << geometry.countEntity(2)
            << " entity3=" << geometry.countEntity(3)
            << " allocated=" << m.allocated << " owned=" << m.owned
            << " active=" << m.active << " owned_fill=" << m.ownedFill
            << " blocks=" << m.blocks << std::endl;

  CHECK_EQ(m.active, fluid);
  CHECK(m.owned > 0);
  CHECK(m.ownedFill > 0.70);

  for (int maxBlocks : {8, 16, 24}) {
    const DecompResult r = measureDecomp(geometry, 2, 2, 2, maxBlocks);
    std::cout << "[feature/geo_fixtures] thin max_blocks=" << maxBlocks
              << " blocks=" << r.blocks << " allocated=" << r.allocated
              << " owned=" << r.owned << " owned_fill=" << r.fill
              << std::endl;
    CHECK_EQ(r.owned, fluid);
    CHECK(r.blocks <= static_cast<std::size_t>(maxBlocks));
    CHECK(r.fill >= 0.65);
  }
}

}  // namespace

int main() {
  checkBulk();
  checkThick();
  checkThin();
  return flbtest::summary("feature/geo_fixtures");
}
