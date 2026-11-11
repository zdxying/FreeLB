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

// geo_decomp_util.h
//
// Shared fixture for feature/geo_bulk, geo_thick and geo_thin: rebuild a
// FillAwareDecomposition from a voxel record and measure its dense footprint.
// The helper is rebuilt on every call so the result is a function of the
// record and the limits only.

#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "freelb.h"
#include "freelb.hh"

namespace flbtest {

constexpr std::uint8_t kDecompVoidFlag = std::uint8_t(1);
constexpr std::uint8_t kDecompBulkFlag = std::uint8_t(2);

template <typename T>
inline std::size_t cell(const flbgeo::VoxelGeometry<T>& geo, int x, int y, int z) {
  return geo.getIndex(Vector<int, 3>{x, y, z});
}

struct DecompResult {
  std::size_t blocks{};
  std::size_t allocated{};
  std::size_t owned{};
  double fill{};
  std::vector<BlockLayoutEntry> layout{};
};

template <typename T>
inline DecompResult measureDecomp(const flbgeo::VoxelGeometry<T>& geometry, int bx,
                                  int by, int bz, int maxBlocks, T target = T(0),
                                  bool verbose = false) {
  BlockGeometryHelper3D<T> helper(
    geometry.getNx(), geometry.getNy(), geometry.getNz(), geometry.getDomain(),
    geometry.getVoxelSize(), 8, 1, 0, false);
  helper.getFlagField().Init(geometry, kDecompBulkFlag, kDecompVoidFlag);
  helper.CreateBlocks(bx, by, bz);
  helper.FillAwareDecomposition(maxBlocks, target, verbose);
  helper.LoadBalancing(1);

  BlockGeometry3D<T> blockgeo(helper);
  BlockFieldManager<FLAG, T, 3> flagFM(blockgeo, kDecompVoidFlag);
  flbgeo::writeVoxelFlags(geometry, flagFM, kDecompBulkFlag, kDecompVoidFlag);
  blockgeo.InitVoxelMap(flagFM, kDecompVoidFlag);

  DecompResult result;
  result.blocks = blockgeo.getBlockNum();
  result.allocated = blockgeo.getTotalCellNum();
  result.owned = blockgeo.getTotalOwnedCellNum(flagFM, kDecompVoidFlag);
  result.fill = result.allocated
                  ? static_cast<double>(result.owned) / static_cast<double>(result.allocated)
                  : 0.;
  result.layout = helper.GetBlockLayout();
  return result;
}

}  // namespace flbtest
