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

// owned_cells.cpp
// The owned-cell traversal must visit each owned cell once and no ghost cell,
// in both dense and VoxelMap blocks, for every CellPhase.

#include <cstddef>
#include <cstdint>
#include <vector>

#include "freelb.h"
#include "freelb.hh"
#include "../../test_util.h"

using T = FLOAT;
int Thread_Num = 1;

static constexpr std::uint8_t VoidFlag = std::uint8_t(1);
static constexpr std::uint8_t ActiveFlag = std::uint8_t(2);

struct CountDynamics {
  static inline std::vector<unsigned int>* seen = nullptr;

  template <typename CELL>
  static void Execute(std::uint8_t, CELL& cell) {
    ++(*seen)[cell.getId()];
  }
  template <typename CELL>
  static void apply(CELL& cell) {
    ++(*seen)[cell.getId()];
  }
};

template <unsigned int D, typename BlockT>
static bool isOwned(const BlockT& block, std::size_t id) {
  const auto loc = block.getLoc(id);
  const auto& mesh = block.getBaseBlock().getMesh();
  const int ol = block.getOverlap();
  for (unsigned int a = 0; a < D; ++a) {
    if (loc[a] < ol || loc[a] >= ol + mesh[a]) return false;
  }
  return true;
}

template <unsigned int D, typename BlockT>
static bool isEdge(const BlockT& block, std::size_t id) {
  const auto loc = block.getLoc(id);
  const auto& mesh = block.getBaseBlock().getMesh();
  const int ol = block.getOverlap();
  for (unsigned int a = 0; a < D; ++a) {
    const int rel = loc[a] - ol;
    if (rel < ol || rel >= mesh[a] - ol) return true;
  }
  return false;
}

template <flbgeo::CellPhase Phase, unsigned int D, typename BlockT, typename LatT,
          typename FlagFMT>
static void checkPhase(const BlockT& block, LatT& lat, const FlagFMT& flagFM,
                       const std::uint8_t* flags, std::uint8_t voidFlag) {
  std::vector<unsigned int> seen(block.getN(), 0);
  CountDynamics::seen = &seen;
  lat.template ApplyOwnedCellDynamics<CountDynamics, Phase>(flagFM);

  std::size_t expected = 0;
  for (std::size_t id = 0; id < block.getN(); ++id) {
    bool want = isOwned<D>(block, id);
    if constexpr (Phase == flbgeo::CellPhase::OwnedEdge) {
      want = want && isEdge<D>(block, id);
    } else if constexpr (Phase == flbgeo::CellPhase::OwnedInterior) {
      want = want && !isEdge<D>(block, id);
    }
    if (flags != nullptr && flags[id] == voidFlag) want = false;
    if (want) ++expected;
    CHECK_EQ(seen[id], want ? 1u : 0u);
  }
  std::size_t total = 0;
  for (unsigned int v : seen) total += v;
  CHECK_EQ(total, expected);
}

template <unsigned int D, typename BlockT>
static void checkVoxelOrder(const BlockT& block, const std::uint8_t* flags,
                            std::uint8_t voidFlag) {
#ifdef _VOX_ENABLED
  const VoxelMap& map = block.getVoxelMap();
  CHECK(map.isInitialized());
  const std::size_t edge = map.getOwnedEdgeNum();
  const std::size_t owned = map.getOwnedNum();
  CHECK(edge <= owned);
  CHECK(owned <= map.getVoxNum());
  for (std::size_t slot = 0; slot < map.getVoxNum(); ++slot) {
    const std::size_t id = map[slot];
    const bool active = flags[id] != voidFlag;
    const bool wantOwned = isOwned<D>(block, id);
    const bool wantEdge = wantOwned && isEdge<D>(block, id);
    CHECK_EQ(bool(map.isOwned(slot)), wantOwned);
    CHECK_EQ(bool(map.isOwnedEdge(slot)), wantEdge);
    CHECK(active);
  }
  (void)edge;
#endif
}

template <typename T, typename LatSet>
static void run2D() {
  constexpr int Nx = 6;
  constexpr int Ny = 5;
  constexpr int overlap = 2;
  AABB<T, 2> domain(Vector<T, 2>{}, Vector<T, 2>{T(Nx), T(Ny)});
  BlockGeometry2D<T> geo(Nx, Ny, 1, domain, T(1), overlap);
  Block2D<T>& block = geo.getBlock(0);
  CHECK_EQ(block.getOwnedNum(), std::size_t(Nx * Ny));

  using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
  constexpr std::uint8_t Void = VoidFlag;
  constexpr std::uint8_t Active = ActiveFlag;
  BlockFieldManager<FLAG, T, 2> flagFM(geo, Void);
  auto& flags = flagFM.getBlockField(0).getField(0);
  BaseConverter<T> conv(LatSet::cs2);
  ValuePack init(conv.getLatRhoInit(), Vector<T, LatSet::d>{}, T{});
  BlockLatticeManager<T, LatSet, FIELDS> lat(geo, init, conv);

  // dense: each phase visits exactly its owned cells
  for (std::size_t id = 0; id < block.getN(); ++id) flags[id] = Active;
  checkPhase<flbgeo::CellPhase::Owned, 2>(block, lat, flagFM, nullptr, Void);
  checkPhase<flbgeo::CellPhase::OwnedEdge, 2>(block, lat, flagFM, nullptr, Void);
  checkPhase<flbgeo::CellPhase::OwnedInterior, 2>(block, lat, flagFM, nullptr, Void);

  // voxel: owner mask with void cells in both owned and ghost regions
  auto paint = [&](int m) {
    for (std::size_t id = 0; id < block.getN(); ++id) {
      const auto loc = block.getLoc(id);
      flags[id] = ((loc[0] + 2 * loc[1] + m) % 3 == 0) ? Active : Void;
    }
  };
  auto snapshot = [&]() {
    std::vector<std::uint8_t> v(block.getN());
    for (std::size_t id = 0; id < v.size(); ++id) v[id] = flags[id];
    return v;
  };
  paint(0);
  geo.InitVoxelMap(flagFM);
  {
    const auto flagCopy = snapshot();
    checkVoxelOrder<2>(block, flagCopy.data(), Void);
    checkPhase<flbgeo::CellPhase::Owned, 2>(block, lat, flagFM, flagCopy.data(), Void);
    checkPhase<flbgeo::CellPhase::OwnedEdge, 2>(block, lat, flagFM, flagCopy.data(), Void);
    checkPhase<flbgeo::CellPhase::OwnedInterior, 2>(block, lat, flagFM, flagCopy.data(), Void);
  }

  // Default-phase owned traversal matches the explicit Owned phase.
  {
    std::vector<unsigned int> seen(block.getN(), 0);
    CountDynamics::seen = &seen;
    lat.template ApplyOwnedCellDynamics<CountDynamics>(flagFM);
    for (std::size_t id = 0; id < block.getN(); ++id) {
      const bool want = flags[id] != Void && isOwned<2>(block, id);
      CHECK_EQ(seen[id], want ? 1u : 0u);
    }
  }

  // Rebuilding the map must invalidate any cached ownership view.
  paint(1);
  geo.InitVoxelMap(flagFM);
  {
    const auto flagCopy = snapshot();
    checkVoxelOrder<2>(block, flagCopy.data(), Void);
    checkPhase<flbgeo::CellPhase::Owned, 2>(block, lat, flagFM, flagCopy.data(), Void);
  }

  // Full traversal keeps the documented active-cell contract.
  {
    std::vector<unsigned int> seen(block.getN(), 0);
    CountDynamics::seen = &seen;
    lat.template ApplyCellDynamics<CountDynamics>(flagFM);
    for (std::size_t id = 0; id < block.getN(); ++id) {
      const bool want = flags[id] != Void;
      CHECK_EQ(seen[id], want ? 1u : 0u);
    }
  }

  // Field-manager owned traversal agrees with the block ownership predicate.
  BlockFieldManager<RHO<T>, T, 2> rhoFM(geo, T{0});
  auto& rho = rhoFM.getBlockField(0).getField(0);
  T expectedSum{};
  for (std::size_t id = 0; id < block.getN(); ++id) {
    rho[id] = T(static_cast<double>(id) + 1.0);
    if (flags[id] != Void && isOwned<2>(block, id)) expectedSum += rho[id];
  }
  T gotSum{};
  rhoFM.forEachOwned([&](const T& value) { gotSum += value; });
  CHECK_NEAR(gotSum, expectedSum, 1e-12);
}

template <typename T, typename LatSet>
static void run3D() {
  constexpr int Nx = 4;
  constexpr int Ny = 3;
  constexpr int Nz = 3;
  constexpr int overlap = 1;
  AABB<T, 3> domain(Vector<T, 3>{}, Vector<T, 3>{T(Nx), T(Ny), T(Nz)});
  BlockGeometry3D<T> geo(Nx, Ny, Nz, 1, domain, T(1), overlap);
  Block3D<T>& block = geo.getBlock(0);
  CHECK_EQ(block.getOwnedNum(), std::size_t(Nx * Ny * Nz));

  using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
  BlockFieldManager<FLAG, T, 3> flagFM(geo, VoidFlag);
  auto& flags = flagFM.getBlockField(0).getField(0);
  BaseConverter<T> conv(LatSet::cs2);
  ValuePack init(conv.getLatRhoInit(), Vector<T, LatSet::d>{}, T{});
  BlockLatticeManager<T, LatSet, FIELDS> lat(geo, init, conv);

  for (std::size_t id = 0; id < block.getN(); ++id) flags[id] = ActiveFlag;
  checkPhase<flbgeo::CellPhase::Owned, 3>(block, lat, flagFM, nullptr, VoidFlag);
  checkPhase<flbgeo::CellPhase::OwnedEdge, 3>(block, lat, flagFM, nullptr, VoidFlag);
  checkPhase<flbgeo::CellPhase::OwnedInterior, 3>(block, lat, flagFM, nullptr, VoidFlag);

  for (std::size_t id = 0; id < block.getN(); ++id) {
    const auto loc = block.getLoc(id);
    flags[id] = ((loc[0] + loc[1] + 2 * loc[2]) % 4 == 0) ? ActiveFlag : VoidFlag;
  }
  geo.InitVoxelMap(flagFM);
  {
    std::vector<std::uint8_t> flagCopy(block.getN());
    for (std::size_t id = 0; id < flagCopy.size(); ++id) flagCopy[id] = flags[id];
    checkVoxelOrder<3>(block, flagCopy.data(), VoidFlag);
    checkPhase<flbgeo::CellPhase::Owned, 3>(block, lat, flagFM, flagCopy.data(), VoidFlag);
    checkPhase<flbgeo::CellPhase::OwnedEdge, 3>(block, lat, flagFM, flagCopy.data(), VoidFlag);
    checkPhase<flbgeo::CellPhase::OwnedInterior, 3>(block, lat, flagFM, flagCopy.data(), VoidFlag);
  }
}

int main() {
  run2D<T, D2Q9<T>>();
  run3D<T, D3Q19<T>>();
  return flbtest::summary("block/owned_cells");
}
