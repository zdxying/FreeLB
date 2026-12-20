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

// intp_stencil.h
// Shared definition of the coarse->fine interpolation support for the local
// (SharedComm / AddtoSharedIntpComm) and MPI (InitMPIIntpComm) paths.
//
// Support = intersection(fine full block, coarse base block), counted in
// coarse cells.  Each coarse unit expands to 4 (2D) / 8 (3D) stencils reading
// a 2x2 (2x2x2) coarse neighbourhood and writing one fine cell; coordinates
// clamp to the block's FULL extent.  No source lies outside a block, so both
// MPI sides enumerate the same set (send == recv * SrcNum).
//
// Layouts per coarse unit:
//   local: [SrcNum coarse ids..., 1 fine id] per stencil
//   send:  NumStencils * SrcNum coarse ids, stencil-major
//   recv:  NumStencils fine ids, same shift order

#pragma once

#include <cmath>
#include <cstddef>
#include <vector>

#include "geometry/basic_geometry.h"

namespace intp {

template <unsigned int D>
constexpr std::size_t SrcNum() {
  static_assert(D == 2 || D == 3, "Intp stencil only defined for 2D/3D");
  return D == 2 ? 4 : 8;
}

// Emit one coarse unit's NumStencils stencils (shift order matches getIntpWeight<D>()).
template <unsigned int D, typename T, typename FineIdx, typename CoarseIdx>
inline void EmitStencil(const Vector<int, D>& f, const Vector<int, D>& c0,
                        const BasicBlock<T, D>& FFull, const BasicBlock<T, D>& CFull,
                        FineIdx fineIdx, CoarseIdx coarseIdx,
                        std::vector<std::size_t>* SendRecvCells,
                        std::vector<std::size_t>* Sends, std::vector<std::size_t>* Recvs) {
  constexpr std::size_t SrcN = SrcNum<D>();
  constexpr int NumStencils = 1 << D;

  for (int shift = 0; shift < NumStencils; ++shift) {
    Vector<int, D> fshift{}, cshift{};
    for (unsigned int i = 0; i < D; ++i) {
      fshift[i] = (shift >> i) & 1;
      cshift[i] = fshift[i];
    }
    // fine target of this stencil: one entry per stencil on the MPI side
    if (Recvs) Recvs->push_back(fineIdx(f + fshift));
    // SrcN coarse sources of this stencil
    for (unsigned int s = 0; s < SrcN; ++s) {
      Vector<int, D> soff{};
      for (unsigned int i = 0; i < D; ++i) soff[i] = (s >> i) & 1;
      const std::size_t cid = coarseIdx(c0 + cshift + soff);
      if (SendRecvCells) SendRecvCells->push_back(cid);
      if (Sends) Sends->push_back(cid);
    }
    // local layout: the fine target follows its stencil's sources
    if (SendRecvCells) SendRecvCells->push_back(fineIdx(f + fshift));
  }
}

// Build layouts for a fine/coarse base-block pair; output vectors may be null.
template <unsigned int D, typename T>
void BuildStencil(const BasicBlock<T, D>& FBase, const BasicBlock<T, D>& CBase,
                  int fineOverlap, int coarseOverlap,
                  std::vector<std::size_t>* SendRecvCells,
                  std::vector<std::size_t>* Sends, std::vector<std::size_t>* Recvs) {
  // full (overlapped) blocks; overlaps can differ (level rule: 2 above level 0)
  const BasicBlock<T, D> FFull(FBase.getExtBlock(fineOverlap));
  const BasicBlock<T, D> CFull(CBase.getExtBlock(coarseOverlap));

  const T Fvox = FFull.getVoxelSize();
  const T Cvox = CFull.getVoxelSize();

  // support = intersection(fine full, coarse base), in coarse cells
  const AABB<T, D> intsec = getIntersection(FFull, CBase);
  Vector<int, D> CN{}, startF{}, startC{};
  for (unsigned int i = 0; i < D; ++i) {
    CN[i] = static_cast<int>(std::round(intsec.getExtension()[i] / Cvox));
    startF[i] = static_cast<int>(std::round((intsec.getMin()[i] - FFull.getMin()[i]) / Fvox));
    // shift 1 coarse voxel to the left bottom for the interpolation templates
    startC[i] = static_cast<int>(std::round((intsec.getMin()[i] - CFull.getMin()[i]) / Cvox)) - 1;
  }

  // clamp into the FULL block (halo included)
  auto fineIdx = [&](const Vector<int, D>& loc) {
    Vector<int, D> l;
    for (unsigned int i = 0; i < D; ++i)
      l[i] = loc[i] < 0 ? 0 : (loc[i] >= FFull.getMesh()[i] ? FFull.getMesh()[i] - 1 : loc[i]);
    return FFull.getIndex(l);
  };
  auto coarseIdx = [&](const Vector<int, D>& loc) {
    Vector<int, D> l;
    for (unsigned int i = 0; i < D; ++i)
      l[i] = loc[i] < 0 ? 0 : (loc[i] >= CFull.getMesh()[i] ? CFull.getMesh()[i] - 1 : loc[i]);
    return CFull.getIndex(l);
  };

  Vector<int, D> f{}, c0{};
  for (int iy = 0; iy < CN[1]; ++iy) {
    f[1] = iy * 2 + startF[1];
    c0[1] = iy + startC[1];
    for (int ix = 0; ix < CN[0]; ++ix) {
      f[0] = ix * 2 + startF[0];
      c0[0] = ix + startC[0];
      if constexpr (D == 3) {
        for (int iz = 0; iz < CN[2]; ++iz) {
          f[2] = iz * 2 + startF[2];
          c0[2] = iz + startC[2];
          EmitStencil<D>(f, c0, FFull, CFull, fineIdx, coarseIdx, SendRecvCells, Sends, Recvs);
        }
      } else {
        EmitStencil<D>(f, c0, FFull, CFull, fineIdx, coarseIdx, SendRecvCells, Sends, Recvs);
      }
    }
  }
}

}  // namespace intp
