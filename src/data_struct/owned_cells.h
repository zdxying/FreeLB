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

// owned_cells.h
// Traversal over owned block cells only.

#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>

#include "data_struct/voxel_map.h"
#include "utils/alias.h"

namespace flbgeo {

enum class CellPhase : std::uint8_t { Owned, OwnedEdge, OwnedInterior };

namespace detail {

template <bool Parallel, unsigned int D, typename BlockT, typename Func>
inline void forEachCellBox(const BlockT& block, int i0, int i1, int j0, int j1,
                           int k0, int k1, Func func) {
  if (i0 >= i1 || j0 >= j1 || k0 >= k1) return;
  const auto& proj = block.getProjection();
#ifdef SingleBlock_OMP
  if constexpr (Parallel) {
    if constexpr (D == 2) {
#pragma omp parallel for num_threads(Thread_Num) schedule(static) firstprivate(func)
      for (int j = j0; j < j1; ++j) {
        std::size_t id = static_cast<std::size_t>(j) * proj[1] + i0;
        for (int i = i0; i < i1; ++i, ++id) func(id);
      }
    } else if constexpr (D == 3) {
#pragma omp parallel for num_threads(Thread_Num) schedule(static) firstprivate(func)
      for (int k = k0; k < k1; ++k) {
        for (int j = j0; j < j1; ++j) {
          std::size_t id = static_cast<std::size_t>(k) * proj[2] +
                           static_cast<std::size_t>(j) * proj[1] + i0;
          for (int i = i0; i < i1; ++i, ++id) func(id);
        }
      }
    }
    return;
  }
#endif
  if constexpr (D == 2) {
    for (int j = j0; j < j1; ++j) {
      std::size_t id = static_cast<std::size_t>(j) * proj[1] + i0;
      for (int i = i0; i < i1; ++i, ++id) func(id);
    }
  } else if constexpr (D == 3) {
    for (int k = k0; k < k1; ++k) {
      for (int j = j0; j < j1; ++j) {
        std::size_t id = static_cast<std::size_t>(k) * proj[2] +
                         static_cast<std::size_t>(j) * proj[1] + i0;
        for (int i = i0; i < i1; ++i, ++id) func(id);
      }
    }
  }
}

template <CellPhase Phase, bool Parallel, unsigned int D, typename BlockT, typename Func>
inline void forEachOwnedDense(const BlockT& block, Func func) {
  const int ol = block.getOverlap();
  const auto& mesh = block.getBaseBlock().getMesh();
  const int x0 = ol;
  const int y0 = ol;
  const int z0 = (D == 3) ? ol : 0;
  const int x1 = ol + mesh[0];
  const int y1 = ol + mesh[1];
  const int z1 = (D == 3) ? ol + mesh[2] : 1;
  if (mesh[0] <= 0 || mesh[1] <= 0 || (D == 3 && mesh[2] <= 0)) return;

  if constexpr (Phase == CellPhase::Owned) {
    forEachCellBox<Parallel, D>(block, x0, x1, y0, y1, z0, z1, func);
    return;
  }

  auto split = [ol](int len) {
    const int m0 = std::min(ol, len);
    const int m1 = std::max(len - ol, m0);
    return std::pair<int, int>{m0, m1};
  };
  const auto [xm0, xm1] = split(mesh[0]);
  const auto [ym0, ym1] = split(mesh[1]);
  const auto [zm0, zm1] = [&]() -> std::pair<int, int> {
    if constexpr (D == 3) return split(mesh[2]);
    return {0, 1};
  }();

  if constexpr (Phase == CellPhase::OwnedInterior) {
    forEachCellBox<Parallel, D>(block, x0 + xm0, x0 + xm1, y0 + ym0, y0 + ym1,
                                z0 + zm0, z0 + zm1, func);
  } else {
    // Disjoint strips covering the owned box.
    forEachCellBox<Parallel, D>(block, x0, x0 + xm0, y0, y1, z0, z1, func);
    forEachCellBox<Parallel, D>(block, x0 + xm1, x1, y0, y1, z0, z1, func);
    forEachCellBox<Parallel, D>(block, x0 + xm0, x0 + xm1, y0, y0 + ym0, z0, z1, func);
    forEachCellBox<Parallel, D>(block, x0 + xm0, x0 + xm1, y0 + ym1, y1, z0, z1, func);
    if constexpr (D == 3) {
      forEachCellBox<Parallel, D>(block, x0 + xm0, x0 + xm1, y0 + ym0, y0 + ym1,
                                  z0, z0 + zm0, func);
      forEachCellBox<Parallel, D>(block, x0 + xm0, x0 + xm1, y0 + ym0, y0 + ym1,
                                  z0 + zm1, z1, func);
    }
  }
}

#ifdef _VOX_ENABLED
template <bool Parallel, CellPhase Phase, typename Func>
inline void forEachOwnedVoxel(const VoxelMap& map, Func func) {
  const std::size_t n = map.getVoxNum();
#ifdef SingleBlock_OMP
  if constexpr (Parallel) {
#pragma omp parallel for num_threads(Thread_Num) schedule(static) firstprivate(func)
    for (std::size_t slot = 0; slot < n; ++slot) {
      if constexpr (Phase == CellPhase::Owned) {
        if (!map.isOwned(slot)) continue;
      } else if constexpr (Phase == CellPhase::OwnedEdge) {
        if (!map.isOwnedEdge(slot)) continue;
      } else {
        if (!map.isOwned(slot) || map.isOwnedEdge(slot)) continue;
      }
      func(map[slot]);
    }
    return;
  }
#endif
  for (std::size_t slot = 0; slot < n; ++slot) {
    if constexpr (Phase == CellPhase::Owned) {
      if (!map.isOwned(slot)) continue;
    } else if constexpr (Phase == CellPhase::OwnedEdge) {
      if (!map.isOwnedEdge(slot)) continue;
    } else {
      if (!map.isOwned(slot) || map.isOwnedEdge(slot)) continue;
    }
    func(map[slot]);
  }
}
#endif

}  // namespace detail

// Parallel enables per-block OpenMP under SingleBlock_OMP.
template <CellPhase Phase = CellPhase::Owned, bool Parallel = false, typename BlockT,
          typename Func>
inline void forEachOwnedCell(const BlockT& block, Func func) {
#ifdef _VOX_ENABLED
  const VoxelMap& map = block.getVoxelMap();
  if (map.isInitialized()) {
    detail::forEachOwnedVoxel<Parallel, Phase>(map, func);
    return;
  }
#endif
  detail::forEachOwnedDense<Phase, Parallel, BlockT::dim>(block, func);
}

}  // namespace flbgeo
