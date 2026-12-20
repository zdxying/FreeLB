/* This file is part of FreeLB
 *
 * Copyright (C) 2024 Yuan Man
 * E-mail contact: ymmanyuan@outlook.com
 * The most recent progress of FreeLB will be updated at
 * <https://github.com/zdxying/FreeLB>
 *
 * FreeLB is free software: you can redistribute it and/or modify it under the terms of the GNU
 * General Public License as published by the Free Software Foundation, either version 3 of the
 * License, or (at your option) any later version.
 *
 * FreeLB is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even
 * the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public
 * License for more details.
 *
 * You should have received a copy of the GNU General Public License along with FreeLB. If not, see
 * <https://www.gnu.org/licenses/>.
 *
 */

// aver_stencil.h
// Shared definition of the fine->coarse averaging support for the local
// (SharedComm / AddtoSharedAverComm) and MPI (InitMPIAverComm) paths.
//
// Support = intersection(coarse FULL block, fine base block), counted in
// coarse cells.  Each coarse cell averages its 2x2 (2D) / 2x2x2 (3D) fine
// neighbourhood; out-of-block coordinates clamp to the fine full block.
// Both MPI sides enumerate the same set, so send == recv * SrcNum.
//
// Fine sources use the coarsened-fine frame (origin FBase.min - 0.5*Fvox,
// cell 2*Fvox).
//
// Layouts: local [SrcNum fine ids..., 1 coarse id] per coarse cell;
// MPI send = SrcNum fine ids; MPI recv = 1 coarse id.

#pragma once

#include <cmath>
#include <array>
#include <cstddef>
#include <vector>

#include "geometry/basic_geometry.h"

namespace aver {

template <unsigned int D>
constexpr std::size_t SrcNum() {
  static_assert(D == 2 || D == 3, "Aver stencil only defined for 2D/3D");
  return D == 2 ? 4 : 8;
}

// Emit one coarse cell's fine sources and coarse target into the requested layouts.
template <unsigned int D, typename CoarseIdx, typename RefinedStencil>
inline void EmitNeighbourhood(const Vector<int, D>& c, const Vector<int, D>& cc,
                              CoarseIdx coarseIdx, RefinedStencil refinedStencil,
                              std::vector<std::size_t>* SendRecvCells,
                              std::vector<std::size_t>* Sends, std::vector<std::size_t>* Recvs) {
  constexpr std::size_t SrcN = SrcNum<D>();
  const std::size_t cid = coarseIdx(cc);
  if (Recvs) Recvs->push_back(cid);
  const auto ids = refinedStencil(c);
  for (unsigned int s = 0; s < SrcN; ++s) {
    if (SendRecvCells) SendRecvCells->push_back(ids[s]);
    if (Sends) Sends->push_back(ids[s]);
  }
  // local layout: the coarse target follows its fine sources
  if (SendRecvCells) SendRecvCells->push_back(cid);
}

// Build layouts for a coarse/fine base-block pair; output vectors may be null.
// Non-null outputs are consistent: Sends.size() == Recvs.size() * SrcNum.
template <unsigned int D, typename T>
void BuildAverStencil(const BasicBlock<T, D>& CBase, const BasicBlock<T, D>& FBase,
                      int coarseOverlap, int fineOverlap,
                      std::vector<std::size_t>* SendRecvCells,
                      std::vector<std::size_t>* Sends, std::vector<std::size_t>* Recvs) {
  // the full (overlapped) blocks, same construction as Block2D(base, olap)
  const BasicBlock<T, D> CFull(CBase.getExtBlock(coarseOverlap));
  const BasicBlock<T, D> FFull(FBase.getExtBlock(fineOverlap));

  const T Fvox = FBase.getVoxelSize();
  const T Cvox = Fvox * T(2);

  // support = intersection(coarse FULL, fine base), in coarse cells
  const AABB<T, D> intsec = getIntersection(CFull, FBase);

  // coarsened-fine frame: origin half a fine cell below FBase.min, cell 2*Fvox
  Vector<int, D> nCmesh{}, nCstart{}, nCnum{};
  for (unsigned int i = 0; i < D; ++i) {
    nCmesh[i] = static_cast<int>(std::round(FBase.getExtension()[i] / Cvox)) + 1;
    nCnum[i] = static_cast<int>(std::round(intsec.getExtension()[i] / Cvox));
    nCstart[i] =
      static_cast<int>(std::round((intsec.getMin()[i] - FBase.getMin()[i]) / Cvox + T(0.5)));
  }

  // coarse target index of the support start, in the coarse FULL frame
  Vector<int, D> startC{};
  for (unsigned int i = 0; i < D; ++i)
    startC[i] = static_cast<int>(std::round((intsec.getMin()[i] - CFull.getMin()[i]) / Cvox));

  auto coarseIdx = [&](const Vector<int, D>& loc) { return CFull.getIndex(loc); };
  // refined index in the coarsened-fine frame (loc*2)
  auto refinedIdx = [&](const Vector<int, D>& loc) {
    if constexpr (D == 2) {
      const std::size_t m2 = static_cast<std::size_t>(nCmesh[0] * 2);
      return static_cast<std::size_t>(loc[0]) +
             static_cast<std::size_t>(loc[1]) * m2;
    } else {
      const std::size_t mx2 = static_cast<std::size_t>(nCmesh[0] * 2);
      const std::size_t XY = mx2 * static_cast<std::size_t>(nCmesh[1] * 2);
      return static_cast<std::size_t>(loc[0]) +
             static_cast<std::size_t>(loc[1]) * mx2 +
             static_cast<std::size_t>(loc[2]) * XY;
    }
  };
  // neighbourhood offsets on the refined mesh, clamped to nCmesh*2
  auto refinedStencil = [&](const Vector<int, D>& c) {
    std::array<std::size_t, SrcNum<3>()> ids{};
    constexpr std::size_t SrcN = SrcNum<D>();
    const Vector<int, D> base = c * 2;
    for (unsigned int s = 0; s < SrcN; ++s) {
      Vector<int, D> p = base;
      for (unsigned int i = 0; i < D; ++i) {
        p[i] += (s >> i) & 1;
        const int m2 = nCmesh[i] * 2;
        p[i] = p[i] < 0 ? 0 : (p[i] >= m2 ? m2 - 1 : p[i]);
      }
      ids[s] = refinedIdx(p);
    }
    return ids;
  };
  (void)FFull;

  Vector<int, D> c{}, cc{};
  for (int iy = 0; iy < nCnum[1]; ++iy) {
    c[1] = iy + nCstart[1];
    cc[1] = iy + startC[1];
    for (int ix = 0; ix < nCnum[0]; ++ix) {
      c[0] = ix + nCstart[0];
      cc[0] = ix + startC[0];
      if constexpr (D == 3) {
        for (int iz = 0; iz < nCnum[2]; ++iz) {
          c[2] = iz + nCstart[2];
          cc[2] = iz + startC[2];
          EmitNeighbourhood<D>(c, cc, coarseIdx, refinedStencil, SendRecvCells, Sends, Recvs);
        }
      } else {
        EmitNeighbourhood<D>(c, cc, coarseIdx, refinedStencil, SendRecvCells, Sends, Recvs);
      }
    }
  }
  (void)startC;
}

}  // namespace aver
