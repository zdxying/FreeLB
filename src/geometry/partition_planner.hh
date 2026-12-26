/* This file is part of FreeLB
 *
 * Copyright (C) 2024 Yuan Man
 * E-mail contact: ymmanyuan@outlook.com
 * The most recent progress of FreeLB will be updated at
 * <https://github.com/zdxying/FreeLB>
 *
 * FreeLB is free software: you can redistribute it and/or modify it under
 * the terms of the GNU General Public License as published by the Free Software
 * Foundation, either version 3 of the License, or (at your option) any later
 * version.
 *
 * FreeLB is distributed in the hope that it will be useful, but WITHOUT ANY
 * WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
 * A PARTICULAR PURPOSE. See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along with
 * FreeLB. If not, see <https://www.gnu.org/licenses/>.
 *
 */

// partition_planner.hh
// Active-cell prefix sums, rank-first recursive box partition and metrics.

#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "geometry/partition_types.h"

namespace flbgeo {

template <unsigned int D>
struct PartitionBox {
  Vector<int, D> Lo{};
  Vector<int, D> Hi{};
};

// Active-cell grid in the base block's local index frame.  The prefix sum is
// built once per planning/metrics call, so a candidate cut's active weight is
// O(1) for 2-D and 3-D boxes.
template <typename T, unsigned int D>
class PartitionGrid {
 private:
  int _Nx;
  int _Ny;
  int _Nz;
  std::vector<std::uint8_t> _Active;
  std::vector<std::size_t> _Prefix;
  std::size_t _ActiveFaces = 0;
  std::size_t _TotalActive = 0;

  std::size_t prefIndex(int x, int y, int z) const {
    return (static_cast<std::size_t>(z) * (_Ny + 1) + y) * (_Nx + 1) + x;
  }

  bool activeXYZ(int x, int y, int z) const {
    if (_Active.empty()) return true;
    const std::size_t id = cellIndex(x, y, z);
    return id < _Active.size() && _Active[id] != 0;
  }

 public:
  PartitionGrid(const BasicBlock<T, D>& base,
                const std::vector<std::uint8_t>& active)
      : _Nx(base.getNx()),
        _Ny(base.getNy()),
        _Nz(D == 3 ? base.getNz() : 1),
        _Active(active) {
    _Prefix.assign(static_cast<std::size_t>(_Nx + 1) * (_Ny + 1) * (_Nz + 1),
                   std::size_t{0});
    for (int z = 0; z < _Nz; ++z) {
      for (int y = 0; y < _Ny; ++y) {
        for (int x = 0; x < _Nx; ++x) {
          const std::size_t a = activeXYZ(x, y, z) ? std::size_t{1} : std::size_t{0};
          _TotalActive += a;
          _Prefix[prefIndex(x + 1, y + 1, z + 1)] =
              a + _Prefix[prefIndex(x, y + 1, z + 1)] +
              _Prefix[prefIndex(x + 1, y, z + 1)] +
              _Prefix[prefIndex(x + 1, y + 1, z)] -
              _Prefix[prefIndex(x, y, z + 1)] -
              _Prefix[prefIndex(x, y + 1, z)] -
              _Prefix[prefIndex(x + 1, y, z)] +
              _Prefix[prefIndex(x, y, z)];
          if (x + 1 < _Nx && activeXYZ(x + 1, y, z))
            _ActiveFaces += static_cast<std::size_t>(a);
          if (y + 1 < _Ny && activeXYZ(x, y + 1, z))
            _ActiveFaces += static_cast<std::size_t>(a);
          if (z + 1 < _Nz && activeXYZ(x, y, z + 1))
            _ActiveFaces += static_cast<std::size_t>(a);
        }
      }
    }
  }

  int getNx() const { return _Nx; }
  int getNy() const { return _Ny; }
  int getNz() const { return _Nz; }
  std::size_t getActiveFaces() const { return _ActiveFaces; }
  std::size_t getTotalActive() const { return _TotalActive; }

  std::size_t cellIndex(int x, int y, int z) const {
    if constexpr (D == 2) {
      (void)z;
      return static_cast<std::size_t>(x) +
             static_cast<std::size_t>(y) * _Nx;
    } else {
      return static_cast<std::size_t>(x) +
             (static_cast<std::size_t>(y) +
              static_cast<std::size_t>(z) * _Ny) *
                 _Nx;
    }
  }

  std::size_t cellIndex(const Vector<int, D>& loc) const {
    if constexpr (D == 2) return cellIndex(loc[0], loc[1], 0);
    else return cellIndex(loc[0], loc[1], loc[2]);
  }

  bool activeAt(const Vector<int, D>& loc) const {
    if (_Active.empty()) return true;
    const std::size_t id = cellIndex(loc);
    return id < _Active.size() && _Active[id] != 0;
  }

  std::size_t sumBox(const Vector<int, D>& lo,
                     const Vector<int, D>& hi) const {
    for (unsigned int d = 0; d < D; ++d) {
      if (lo[d] > hi[d]) return 0;
    }
    const int x0 = lo[0];
    const int y0 = lo[1];
    const int x1 = hi[0] + 1;
    const int y1 = hi[1] + 1;
    const int z0 = (D == 3) ? lo[2] : 0;
    const int z1 = (D == 3) ? hi[2] + 1 : 1;
    return _Prefix[prefIndex(x1, y1, z1)] -
           _Prefix[prefIndex(x0, y1, z1)] -
           _Prefix[prefIndex(x1, y0, z1)] -
           _Prefix[prefIndex(x1, y1, z0)] +
           _Prefix[prefIndex(x0, y0, z1)] +
           _Prefix[prefIndex(x0, y1, z0)] +
           _Prefix[prefIndex(x1, y0, z0)] -
           _Prefix[prefIndex(x0, y0, z0)];
  }
};

// Exact active bounding box via per-axis binary searches on prefix sums:
// O(D log extent) O(1) box queries instead of scanning every voxel in the box.
template <typename T, unsigned int D>
bool TrimBoxToActive(const PartitionGrid<T, D>& grid, PartitionBox<D>& box) {
  if (grid.sumBox(box.Lo, box.Hi) == 0) return false;
  for (unsigned int d = 0; d < D; ++d) {
    int a = box.Lo[d], b = box.Hi[d];
    while (a < b) {
      const int mid = a + (b - a) / 2;
      PartitionBox<D> sub = box;
      sub.Hi[d] = mid;
      if (grid.sumBox(sub.Lo, sub.Hi) > 0) {
        b = mid;
      } else {
        a = mid + 1;
      }
    }
    box.Lo[d] = a;
    b = box.Hi[d];
    while (a < b) {
      const int mid = a + (b - a + 1) / 2;
      PartitionBox<D> sub = box;
      sub.Lo[d] = mid;
      if (grid.sumBox(sub.Lo, sub.Hi) > 0) {
        a = mid;
      } else {
        b = mid - 1;
      }
    }
    box.Hi[d] = a;
  }
  return true;
}

template <unsigned int D>
struct CutChoice {
  bool Valid = false;
  int Axis = -1;
  int Cut = -1;
  int LeftParts = 1;
  double Score = std::numeric_limits<double>::max();
};

// Local cut score estimates the terms of ComputePartitionCost() weighted by
// params.Weights: worst per-part active and allocated ratios (active against
// the global rank target for crossRank, local block target for same-rank cuts),
// the halo volume of the two trimmed child boxes over their base volume, and
// the cut's share of the fixed global active-face count.  For crossRank ==
// false (a cut between blocks on the same rank) the cross-rank cut term is zero.
// BlockOverhead is constant per target part budget and omitted from the argmin.
template <typename T, unsigned int D>
CutChoice<D> ChooseCut(const PartitionGrid<T, D>& grid,
                       const PartitionBox<D>& box, int parts,
                       const PartitionParams& params, bool crossRank = true) {
  CutChoice<D> best;
  const std::size_t total = grid.sumBox(box.Lo, box.Hi);
  if (parts <= 1 || total == 0) return best;

  // Order-independent total order so coarse and refined candidates give the
  // same answer regardless of evaluation order.
  auto better = [&](const CutChoice<D>& a, const CutChoice<D>& b) {
    if (!b.Valid) return true;
    if (!a.Valid) return false;
    if (a.Score != b.Score) return a.Score < b.Score;
    const int aDiff = std::abs(a.LeftParts - (parts - a.LeftParts));
    const int bDiff = std::abs(b.LeftParts - (parts - b.LeftParts));
    if (aDiff != bDiff) return aDiff < bDiff;
    const int aExt = box.Hi[a.Axis] - box.Lo[a.Axis] + 1;
    const int bExt = box.Hi[b.Axis] - box.Lo[b.Axis] + 1;
    if (aExt != bExt) return aExt > bExt;
    if (a.Axis != b.Axis) return a.Axis < b.Axis;
    return a.Cut < b.Cut;
  };

  const int ov = std::max(0, params.Overlap);
  const double totD = static_cast<double>(total);
  const double partsD = static_cast<double>(parts);
  const double activeFacesD = std::max(1.0, static_cast<double>(grid.getActiveFaces()));
  const PartitionCostWeights& w = params.Weights;

  auto evalPos = [&](int axis, int c, CutChoice<D>& out) {
    out = CutChoice<D>{};
    PartitionBox<D> left = box;
    left.Hi[axis] = c - 1;
    PartitionBox<D> right = box;
    right.Lo[axis] = c;
    const std::size_t leftActive = grid.sumBox(left.Lo, left.Hi);
    if (leftActive == 0 || leftActive >= total) return;

    int leftParts = static_cast<int>(std::lround(
        static_cast<double>(parts) * static_cast<double>(leftActive) / totD));
    if (leftParts < 1) leftParts = 1;
    if (leftParts > parts - 1) leftParts = parts - 1;
    const int rightParts = parts - leftParts;

    const double laD = static_cast<double>(leftActive);
    const double raD = static_cast<double>(total - leftActive);
    const double lpD = static_cast<double>(leftParts);
    const double rpD = static_cast<double>(rightParts);
    // Rank cuts are measured against the global per-rank target, not the
    // subtree mean: integer lp rounding makes subtree means deviate from the
    // global mean, and global MaxActiveRatio is what the solver step sees.
    const int globalRanks = std::max(1, params.Ranks > 0 ? params.Ranks : parts);
    const double targetPerPart =
        crossRank
            ? (static_cast<double>(grid.getTotalActive()) /
               static_cast<double>(globalRanks))
            : (totD / partsD);
    const double activeRatio =
        targetPerPart > 0 ? std::max(laD / lpD, raD / rpD) / targetPerPart : 0.0;
    double activeTerm = activeRatio;
    if (crossRank && params.ActiveBalancePenalty > 0) {
      const double over = activeRatio - (1.0 + params.ActiveBalanceCap);
      if (over > 0) activeTerm += params.ActiveBalancePenalty * over * over;
    }

    // Estimate child footprints after trimming to their active bounding boxes:
    // this rewards cuts that isolate void gaps between active clusters and
    // matches the exact 2-leaf Overlap/Allocated terms when lp and rp are 1.
    PartitionBox<D> trimL = left;
    PartitionBox<D> trimR = right;
    TrimBoxToActive(grid, trimL);
    TrimBoxToActive(grid, trimR);
    double allocL = 1.0, allocR = 1.0, baseL = 1.0, baseR = 1.0;
    for (unsigned int d = 0; d < D; ++d) {
      const int nL = trimL.Hi[d] - trimL.Lo[d] + 1;
      const int nR = trimR.Hi[d] - trimR.Lo[d] + 1;
      baseL *= static_cast<double>(nL);
      baseR *= static_cast<double>(nR);
      allocL *= static_cast<double>(nL + 2 * ov);
      allocR *= static_cast<double>(nR + 2 * ov);
    }
    const double allocatedRatio =
        std::max(allocL / lpD, allocR / rpD) / ((allocL + allocR) / partsD);
    const double baseSum = baseL + baseR;
    const double overlapRatio =
        baseSum > 0 ? (allocL + allocR - baseSum) / baseSum : 0.0;

    double crossCutRatio = 0.0;
    if (crossRank) {
      PartitionBox<D> planeLeft = box;
      planeLeft.Lo[axis] = planeLeft.Hi[axis] = c - 1;
      PartitionBox<D> planeRight = box;
      planeRight.Lo[axis] = planeRight.Hi[axis] = c;
      const double planeL =
          static_cast<double>(grid.sumBox(planeLeft.Lo, planeLeft.Hi));
      const double planeR =
          static_cast<double>(grid.sumBox(planeRight.Lo, planeRight.Hi));
      crossCutRatio = 0.5 * (planeL + planeR) / activeFacesD;
    }

    out.Valid = true;
    out.Axis = axis;
    out.Cut = c;
    out.LeftParts = leftParts;
    out.Score = w.ActiveBalance * activeTerm +
                w.AllocatedBalance * allocatedRatio +
                w.Overlap * overlapRatio + w.CrossRankCut * crossCutRatio;
  };

  for (int axis = 0; axis < static_cast<int>(D); ++axis) {
    const int lo = box.Lo[axis];
    const int hi = box.Hi[axis];
    const int extent = hi - lo + 1;
    if (extent < 2) continue;
    int stride = 1;
    if (params.MaxCutCandidates > 0 && extent - 1 > params.MaxCutCandidates) {
      stride = (extent - 1 + params.MaxCutCandidates - 1) /
               params.MaxCutCandidates;
    }

    std::vector<int> positions;
    for (int c = lo + 1; c <= hi; c += stride) positions.push_back(c);
    if (positions.back() != hi) positions.push_back(hi);

    std::vector<CutChoice<D>> coarse;
    coarse.reserve(positions.size());
    for (int c : positions) {
      CutChoice<D> cand;
      evalPos(axis, c, cand);
      if (!cand.Valid) continue;
      if (better(cand, best)) best = cand;
      coarse.push_back(cand);
    }

    if (stride <= 1 || params.CutRefineTop <= 0 || coarse.empty()) continue;
    std::sort(coarse.begin(), coarse.end(), better);
    const std::size_t topCount =
        std::min(static_cast<std::size_t>(params.CutRefineTop), coarse.size());
    for (std::size_t i = 0; i < topCount; ++i) {
      const int center = coarse[i].Cut;
      const int rlo = std::max(lo + 1, center - stride + 1);
      const int rhi = std::min(hi, center + stride - 1);
      for (int c = rlo; c <= rhi; ++c) {
        CutChoice<D> cand;
        evalPos(axis, c, cand);
        if (cand.Valid && better(cand, best)) best = cand;
      }
    }
  }
  return best;
}

template <typename T, unsigned int D>
void SplitSameRank(const PartitionGrid<T, D>& grid,
                   const PartitionParams& params, PartitionBox<D> box, int rank,
                   int parts,
                   std::vector<std::pair<PartitionBox<D>, int>>& leaves) {
  if (!TrimBoxToActive(grid, box)) return;
  if (parts <= 1) {
    leaves.emplace_back(box, rank);
    return;
  }
  const CutChoice<D> cut = ChooseCut(grid, box, parts, params, false);
  if (!cut.Valid) {
    leaves.emplace_back(box, rank);
    return;
  }
  PartitionBox<D> left = box;
  left.Hi[cut.Axis] = cut.Cut - 1;
  PartitionBox<D> right = box;
  right.Lo[cut.Axis] = cut.Cut;
  SplitSameRank(grid, params, left, rank, cut.LeftParts, leaves);
  SplitSameRank(grid, params, right, rank, parts - cut.LeftParts, leaves);
}

template <typename T, unsigned int D>
void SplitRankRegion(const PartitionGrid<T, D>& grid,
                     const PartitionParams& params, PartitionBox<D> box,
                     int r0, int r1,
                     std::vector<std::pair<PartitionBox<D>, int>>& leaves) {
  if (!TrimBoxToActive(grid, box)) return;
  const int ranks = r1 - r0;
  if (ranks <= 1) {
    SplitSameRank(grid, params, box, r0, std::max(1, params.Threads), leaves);
    return;
  }
  const CutChoice<D> cut = ChooseCut(grid, box, ranks, params, true);
  if (!cut.Valid) {
    // A degenerate active set (for example a single active cell) cannot give
    // every rank a non-empty box; keep the active cell once rather than
    // duplicating it.
    SplitSameRank(grid, params, box, r0, 1, leaves);
    return;
  }
  PartitionBox<D> left = box;
  left.Hi[cut.Axis] = cut.Cut - 1;
  PartitionBox<D> right = box;
  right.Lo[cut.Axis] = cut.Cut;
  SplitRankRegion(grid, params, left, r0, r0 + cut.LeftParts, leaves);
  SplitRankRegion(grid, params, right, r0 + cut.LeftParts, r1, leaves);
}

template <typename T, unsigned int D>
BasicBlock<T, D> MakeBlockFromBox(const BasicBlock<T, D>& base,
                                  const PartitionBox<D>& box, int blockId) {
  const Vector<int, D> baseIdxMin = base.getIdxBlock().getMin();
  const Vector<T, D> baseMin = base.getMin();
  const T vox = base.getVoxelSize();
  Vector<int, D> idxMin;
  Vector<int, D> idxMax;
  Vector<T, D> minPos;
  Vector<T, D> maxPos;
  for (unsigned int d = 0; d < D; ++d) {
    idxMin[d] = baseIdxMin[d] + box.Lo[d];
    idxMax[d] = baseIdxMin[d] + box.Hi[d];
    minPos[d] = baseMin[d] + static_cast<T>(box.Lo[d]) * vox;
    maxPos[d] = baseMin[d] + static_cast<T>(box.Hi[d] + 1) * vox;
  }
  return BasicBlock<T, D>(vox, AABB<T, D>(minPos, maxPos),
                          AABB<int, D>(idxMin, idxMax), blockId);
}

template <typename T, unsigned int D>
PartitionMetrics MeasurePartitionLayout(
    const BasicBlock<T, D>& base, const std::vector<std::uint8_t>& active,
    const std::vector<BasicBlock<T, D>>& blocks,
    const std::vector<std::vector<int>>& rankBlocks, int overlap,
    const PartitionCostWeights& weights = {}) {
  PartitionMetrics m;
  const int nx = base.getNx();
  const int ny = base.getNy();
  const int nz = (D == 3) ? base.getNz() : 1;
  const std::size_t totalCells =
      static_cast<std::size_t>(nx) * ny * nz;
  int ranks = static_cast<int>(rankBlocks.size());
  if (ranks < 1) ranks = 1;
  m.Ranks = ranks;
  m.Blocks = static_cast<int>(blocks.size());
  m.RankActive.assign(static_cast<std::size_t>(ranks), 0);
  m.RankAllocated.assign(static_cast<std::size_t>(ranks), 0);
  m.RankBase.assign(static_cast<std::size_t>(ranks), 0);
  m.RankBlockCount.assign(static_cast<std::size_t>(ranks), 0);

  // rankBlocks stores block ids; the vector index of a block is not
  // guaranteed to equal its id after every decomposition step.
  std::vector<int> blockRank(blocks.size(), -1);
  if (!rankBlocks.empty()) {
    int maxId = -1;
    for (const BasicBlock<T, D>& b : blocks) {
      maxId = std::max(maxId, b.getBlockId());
    }
    std::vector<int> rankOfId(static_cast<std::size_t>(maxId + 1), -1);
    for (int r = 0; r < static_cast<int>(rankBlocks.size()); ++r) {
      for (int id : rankBlocks[static_cast<std::size_t>(r)]) {
        if (id >= 0 && id <= maxId) {
          rankOfId[static_cast<std::size_t>(id)] = r;
        }
      }
    }
    for (std::size_t bi = 0; bi < blocks.size(); ++bi) {
      const int id = blocks[bi].getBlockId();
      const int r = (id >= 0 && id <= maxId)
                        ? rankOfId[static_cast<std::size_t>(id)]
                        : -1;
      blockRank[bi] = r >= 0 ? r : 0;
    }
  } else {
    for (std::size_t i = 0; i < blocks.size(); ++i) blockRank[i] = 0;
  }

  const int ov = overlap < 0 ? 0 : overlap;
  const Vector<int, D> baseIdxMin = base.getIdxBlock().getMin();
  std::vector<int> ownerRank(totalCells, -1);
  std::vector<int> ownerBlock(totalCells, -1);

  const bool allActive = active.empty();
  auto isActiveCell = [&](std::size_t id) -> bool {
    return allActive || (id < active.size() && active[id] != 0);
  };
  auto cellId = [&](const Vector<int, D>& loc) -> std::size_t {
    if constexpr (D == 2) {
      return static_cast<std::size_t>(loc[0]) +
             static_cast<std::size_t>(loc[1]) * nx;
    } else {
      return static_cast<std::size_t>(loc[0]) +
             (static_cast<std::size_t>(loc[1]) +
              static_cast<std::size_t>(loc[2]) * ny) *
                 nx;
    }
  };
  auto inBase = [&](const Vector<int, D>& loc) -> bool {
    if (loc[0] < 0 || loc[0] >= nx || loc[1] < 0 || loc[1] >= ny) return false;
    if constexpr (D == 3) {
      if (loc[2] < 0 || loc[2] >= nz) return false;
    }
    return true;
  };

  for (std::size_t bi = 0; bi < blocks.size(); ++bi) {
    const BasicBlock<T, D>& b = blocks[bi];
    const int r = blockRank[bi];
    m.TotalBase += b.getN();
    m.RankBase[static_cast<std::size_t>(r)] += b.getN();
    const std::size_t allocated =
        ov > 0 ? b.getExtBlock(ov).getN() : b.getN();
    m.TotalAllocated += allocated;
    m.RankAllocated[static_cast<std::size_t>(r)] += allocated;
    m.RankBlockCount[static_cast<std::size_t>(r)] += 1;

    const Vector<int, D> bMin = b.getIdxBlock().getMin();
    const Vector<int, D> mesh = b.getMesh();
    const int bx0 = mesh[0];
    const int by0 = mesh[1];
    const int bz0 = (D == 3) ? mesh[2] : 1;
    for (int z = 0; z < bz0; ++z) {
      for (int y = 0; y < by0; ++y) {
        for (int x = 0; x < bx0; ++x) {
          Vector<int, D> loc;
          if constexpr (D == 2) {
            loc[0] = x;
            loc[1] = y;
          } else {
            loc[0] = x;
            loc[1] = y;
            loc[2] = z;
          }
          Vector<int, D> g;
          for (unsigned int d = 0; d < D; ++d) {
            g[d] = bMin[d] - baseIdxMin[d] + loc[d];
          }
          if (!inBase(g)) continue;
          const std::size_t id = cellId(g);
          if (isActiveCell(id)) {
            ownerRank[id] = r;
            ownerBlock[id] = static_cast<int>(bi);
          }
        }
      }
    }
  }

  for (int z = 0; z < nz; ++z) {
    for (int y = 0; y < ny; ++y) {
      for (int x = 0; x < nx; ++x) {
        Vector<int, D> loc;
        if constexpr (D == 2) {
          loc[0] = x;
          loc[1] = y;
        } else {
          loc[0] = x;
          loc[1] = y;
          loc[2] = z;
        }
        const std::size_t id = cellId(loc);
        if (!isActiveCell(id)) continue;
        ++m.TotalActive;
        const int r = ownerRank[id];
        if (r >= 0 && r < ranks) {
          ++m.RankActive[static_cast<std::size_t>(r)];
        }
        for (int d = 0; d < static_cast<int>(D); ++d) {
          Vector<int, D> nb = loc;
          nb[d] += 1;
          if (!inBase(nb)) continue;
          const std::size_t nid = cellId(nb);
          if (!isActiveCell(nid)) continue;
          ++m.TotalActiveFaces;
          const int nr = ownerRank[nid];
          if (nr != r) {
            ++m.CrossRankFaces;
          } else if (ownerBlock[nid] != ownerBlock[id]) {
            ++m.SameRankBlockFaces;
          }
        }
      }
    }
  }

  m.MinRankActive = std::numeric_limits<std::size_t>::max();
  m.MinRankAllocated = std::numeric_limits<std::size_t>::max();
  for (int r = 0; r < ranks; ++r) {
    const std::size_t idx = static_cast<std::size_t>(r);
    m.MaxRankActive = std::max(m.MaxRankActive, m.RankActive[idx]);
    m.MinRankActive = std::min(m.MinRankActive, m.RankActive[idx]);
    m.MaxRankAllocated =
        std::max(m.MaxRankAllocated, m.RankAllocated[idx]);
    m.MinRankAllocated =
        std::min(m.MinRankAllocated, m.RankAllocated[idx]);
    m.MaxRankBase = std::max(m.MaxRankBase, m.RankBase[idx]);
    m.MaxBlocksPerRank =
        std::max(m.MaxBlocksPerRank, m.RankBlockCount[idx]);
  }
  const double meanActive =
      static_cast<double>(m.TotalActive) / static_cast<double>(ranks);
  m.MaxActiveRatio =
      meanActive > 0 ? static_cast<double>(m.MaxRankActive) / meanActive : 0.;
  double variance = 0.;
  if (meanActive > 0) {
    for (int r = 0; r < ranks; ++r) {
      const double d =
          static_cast<double>(m.RankActive[static_cast<std::size_t>(r)]) /
              meanActive -
          1.;
      variance += d * d;
    }
  }
  m.ActiveStdDev =
      std::sqrt(variance / static_cast<double>(ranks));
  const double meanAlloc =
      static_cast<double>(m.TotalAllocated) / static_cast<double>(ranks);
  m.MaxAllocatedRatio = meanAlloc > 0
                            ? static_cast<double>(m.MaxRankAllocated) /
                                  meanAlloc
                            : 0.;
  const double meanBase =
      static_cast<double>(m.TotalBase) / static_cast<double>(ranks);
  m.MaxBaseRatio =
      meanBase > 0 ? static_cast<double>(m.MaxRankBase) / meanBase : 0.;
  m.OverlapRatio = m.TotalBase > 0
                       ? static_cast<double>(m.TotalAllocated - m.TotalBase) /
                             static_cast<double>(m.TotalBase)
                       : 0.;
  m.CrossRankCutRatio =
      m.TotalActiveFaces > 0
          ? static_cast<double>(m.CrossRankFaces) /
                static_cast<double>(m.TotalActiveFaces)
          : 0.;
  m.Cost = ComputePartitionCost(m, weights);
  return m;
}

// Checks that a plan can be installed on a helper running expectedRanks MPI
// processes: one rank row per process, unique non-negative block ids and every
// block assigned exactly once.  Pure so tests can exercise rejection without
// terminating an MPI job.
template <typename T, unsigned int D>
bool ValidatePartitionPlanAssignment(const PartitionPlan<T, D>& plan,
                                     int expectedRanks,
                                     std::string* error = nullptr) {
  auto fail = [&](const char* message) {
    if (error != nullptr) *error = message;
    return false;
  };
  if (expectedRanks < 1 ||
      static_cast<int>(plan.RankBlocks.size()) != expectedRanks) {
    return fail("RankBlocks row count does not match the process count");
  }

  std::unordered_map<int, std::size_t> indexOfId;
  indexOfId.reserve(plan.Blocks.size());
  for (std::size_t i = 0; i < plan.Blocks.size(); ++i) {
    const int id = plan.Blocks[i].getBlockId();
    if (id < 0 || !indexOfId.emplace(id, i).second) {
      return fail("block ids must be non-negative and unique");
    }
  }

  std::vector<std::uint8_t> seen(plan.Blocks.size(), 0);
  std::size_t assigned = 0;
  for (const std::vector<int>& row : plan.RankBlocks) {
    for (int id : row) {
      const auto it = indexOfId.find(id);
      if (it == indexOfId.end()) {
        return fail("rank table references an unknown block id");
      }
      if (seen[it->second] != 0) {
        return fail("block id is assigned more than once");
      }
      seen[it->second] = 1;
      ++assigned;
    }
  }
  if (assigned != plan.Blocks.size()) {
    return fail("some blocks are not assigned to any rank");
  }
  return true;
}

template <typename T, unsigned int D>
PartitionPlan<T, D> PlanPartition(const BasicBlock<T, D>& base,
                                  const std::vector<std::uint8_t>& active,
                                  const PartitionParams& params) {
  PartitionParams p = params;
  if (p.Ranks < 1) p.Ranks = 1;
  if (p.Threads < 1) p.Threads = 1;
  if (p.Overlap < 0) p.Overlap = 1;

  PartitionGrid<T, D> grid(base, active);
  PartitionPlan<T, D> plan;
  plan.RankBlocks.resize(static_cast<std::size_t>(p.Ranks));

  PartitionBox<D> root;
  for (unsigned int d = 0; d < D; ++d) {
    root.Lo[d] = 0;
    root.Hi[d] = base.getMesh()[d] - 1;
  }
  std::vector<std::pair<PartitionBox<D>, int>> leaves;
  SplitRankRegion(grid, p, root, 0, p.Ranks, leaves);

  std::sort(leaves.begin(), leaves.end(),
            [](const std::pair<PartitionBox<D>, int>& a,
               const std::pair<PartitionBox<D>, int>& b) {
              for (unsigned int d = 0; d < D; ++d) {
                if (a.first.Lo[d] != b.first.Lo[d]) {
                  return a.first.Lo[d] < b.first.Lo[d];
                }
              }
              for (unsigned int d = 0; d < D; ++d) {
                if (a.first.Hi[d] != b.first.Hi[d]) {
                  return a.first.Hi[d] < b.first.Hi[d];
                }
              }
              return a.second < b.second;
            });

  plan.Blocks.reserve(leaves.size());
  for (std::size_t i = 0; i < leaves.size(); ++i) {
    plan.Blocks.push_back(
        MakeBlockFromBox(base, leaves[i].first, static_cast<int>(i)));
    const int rank = leaves[i].second;
    if (rank >= 0 && rank < p.Ranks) {
      plan.RankBlocks[static_cast<std::size_t>(rank)].push_back(
          static_cast<int>(i));
    }
  }
  plan.Metrics = MeasurePartitionLayout(base, active, plan.Blocks,
                                        plan.RankBlocks, p.Overlap);
  if (p.Verbose) {
    PrintPartitionMetrics(plan.Metrics, "PartitionPlanner");
  }
  return plan;
}

}  // namespace flbgeo
