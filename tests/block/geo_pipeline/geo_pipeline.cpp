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

// geo_pipeline.cpp
//
// Three stages of the block-geometry pipeline that share no fixtures with the
// rest of tests/block:
//   reader   -- BlockReader rebuilds the overlap layout from a block dump
//   refine   -- checkRefineBuffer pins the refined level ring and one-level
//               transitions
//   adaptive -- a 3-D adaptive split pins the block count and dense footprint

#include <cstdint>
#include <iostream>

#include "freelb.h"
#include "freelb.hh"

#include "../../test_util.h"

using T = FLOAT;

namespace {

void checkBlockReader() {
  BlockReader<T, 2> blockreader2d("block2d");
  BlockReader<T, 3> blockreader3d("block3d");

  BlockGeometry2D<T> geo2d(blockreader2d);
  BlockGeometry3D<T> geo3d(blockreader3d);

  // 2 * (10 + 2*2)^2 and 2 * 12^3: the reader must restore the overlap ring.
  CHECK_EQ(geo2d.getTotalCellNum(), std::size_t(392));
  CHECK_EQ(geo3d.getTotalCellNum(), std::size_t(3456));

  BlockFieldManager<FlagField, T, 2> flag2d(geo2d, std::uint8_t(1));
  vtm::ScalarWriter writer2d("flag", flag2d);
  vtm::vtmWriter<T, 2> geoWriter2d("Geo2", geo2d);
  geoWriter2d.addWriterSet(writer2d);
  geoWriter2d.WriteBinary();

  BlockFieldManager<FlagField, T, 3> flag3d(geo3d, std::uint8_t(1));
  vtm::ScalarWriter writer3d("flag", flag3d);
  vtm::vtmWriter<T, 3> geoWriter3d("Geo3", geo3d);
  geoWriter3d.addWriterSet(writer3d);
  geoWriter3d.WriteBinary();
}

void checkRefineBuffer() {
  constexpr int N = 80;
  constexpr T CellLen = T(1);
  AABB<T, 2> cavity(Vector<T, 2>{}, Vector<T, 2>{T(N * CellLen), T(N * CellLen)});
  BlockGeometryHelper2D<T> helper(N, N, cavity, CellLen, 10);
  const int nx = helper.getCellsNx();
  const int ny = helper.getCellsNy();
  std::vector<std::uint8_t> active(static_cast<std::size_t>(nx * ny), 0);
  const int cx = nx / 2;
  const int cy = ny / 2;
  active[static_cast<std::size_t>(cy * nx + cx)] = 1;

  bool refined = false;
  helper.TagRefineLayer(active, refined);
  CHECK(refined);
  const std::uint8_t limit = helper.getLevelLimit();
  for (int j = 0; j < ny; ++j) {
    for (int i = 0; i < nx; ++i) {
      const bool inRing =
        std::abs(i - cx) <= 1 && std::abs(j - cy) <= 1;
      CHECK_EQ(helper.getBlockCell(j * nx + i).getLevel(),
               inRing ? limit : std::uint8_t(0));
    }
  }

  // A second call on an unchanged active set is a no-op.
  bool again = false;
  helper.TagRefineLayer(active, again);
  CHECK(!again);

  // The level transition outside the ring must not jump by more than one.
  helper.CheckRefine();
  for (int j = 0; j < ny; ++j) {
    for (int i = 0; i < nx; ++i) {
      const int l0 = helper.getBlockCell(j * nx + i).getLevel();
      const int di[4] = {1, -1, 0, 0};
      const int dj[4] = {0, 0, 1, -1};
      for (int d = 0; d < 4; ++d) {
        const int ii = i + di[d];
        const int jj = j + dj[d];
        if (ii < 0 || ii >= nx || jj < 0 || jj >= ny) continue;
        const int l1 = helper.getBlockCell(jj * nx + ii).getLevel();
        CHECK(std::abs(l0 - l1) <= 1);
      }
    }
  }
}

void checkAdaptiveDecomposition() {
  constexpr int Ni = 60;
  constexpr int Nj = 60;
  constexpr int Nk = 60;
  constexpr T CellLen = T(1);
  constexpr int MaxBlocks = 9;

  AABB<T, 3> cavity(Vector<T, 3>{}, Vector<T, 3>{T(Ni * CellLen), T(Nj * CellLen),
                                                  T(Nk * CellLen)});
  BlockGeometryHelper3D<T> helper(Ni, Nj, Nk, cavity, CellLen, Ni / 5);
  helper.CreateBlocks();
  helper.AdaptiveOptimization(MaxBlocks);
  helper.LoadBalancing();

  BlockGeometry3D<T> geo(helper);
  std::cout << "Standard deviation: " << ComputeBlockNStdDev(geo.getBasicBlocks())
            << std::endl;
  CHECK_EQ(geo.getBlockNum(), 8);
  CHECK_EQ(geo.getTotalCellNum(), std::size_t(262144));

  BlockFieldManager<FlagField, T, 3> flagFM(geo, std::uint8_t(1));
  flagFM.forEach(cavity,
                 [&](FlagField& field, std::size_t id) { field.SetField(id, std::uint8_t(2)); });
  flagFM.template SetupBoundary<D3Q19<T>>(cavity, std::uint8_t(4));

  vtm::ScalarWriter writer("flag", flagFM);
  vtm::vtmWriter<T, 3> geoWriter("GeoFlag", geo);
  geoWriter.addWriterSet(writer);
  geoWriter.WriteBinary();
}

}  // namespace

int main() {
  checkBlockReader();
  checkRefineBuffer();
  checkAdaptiveDecomposition();
  return flbtest::summary("block/geo_pipeline");
}
