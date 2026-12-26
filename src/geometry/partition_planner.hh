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
#include <array>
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

// Exact number of active-active faces crossing each cut plane of a box along
// each axis.  Result[d][c - box.Lo[d]] is the count of pairs
// (c-1, c) along axis d summed over the other two axes inside the box.
template <typename T, unsigned int D>
std::array<std::vector<std::size_t>, D> ComputeCutFaceCounts(
    const PartitionGrid<T, D>& grid, const PartitionBox<D>& box) {
  std::array<std::vector<std::size_t>, D> faces;
  for (unsigned int d = 0; d < D; ++d) {
    faces[d].assign(static_cast<std::size_t>(box.Hi[d] - box.Lo[d] + 2), 0);
  }
  const int z0 = (D == 3) ? box.Lo[2] : 0;
  const int z1 = (D == 3) ? box.Hi[2] : 0;
  for (int z = z0; z <= z1; ++z) {
    for (int y = box.Lo[1]; y <= box.Hi[1]; ++y) {
      for (int x = box.Lo[0]; x <= box.Hi[0]; ++x) {
        Vector<int, D> loc;
        if constexpr (D == 2) {
          loc[0] = x;
          loc[1] = y;
        } else {
          loc[0] = x;
          loc[1] = y;
          loc[2] = z;
        }
        if (!grid.activeAt(loc)) continue;
        for (unsigned int d = 0; d < D; ++d) {
          if (loc[d] >= box.Hi[d]) continue;
          Vector<int, D> nb = loc;
          nb[d] += 1;
          if (grid.activeAt(nb)) {
            ++faces[d][static_cast<std::size_t>(loc[d] + 1 - box.Lo[d])];
          }
        }
      }
    }
  }
  return faces;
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
// for crossRank cuts the exact number of active-active faces across the cut
// plane over the fixed global active-face count.  The search-only cache-axis
// term penalises children whose contiguous x extent is not their longest axis.
// For crossRank == false (a cut between blocks on the same rank) the cross-rank
// cut term is zero.  BlockOverhead is constant per target part budget and
// omitted from the argmin.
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
    // Prefer splitting higher axes first so the x extent stays longest: x is
    // the contiguous index in every block field, and this matches the RCB
    // layout order on a cube.
    if (a.Axis != b.Axis) return a.Axis > b.Axis;
    return a.Cut < b.Cut;
  };

  const int ov = std::max(0, params.Overlap);
  const double totD = static_cast<double>(total);
  const double partsD = static_cast<double>(parts);
  const double activeFacesD = std::max(1.0, static_cast<double>(grid.getActiveFaces()));
  const PartitionCostWeights& w = params.Weights;
  std::array<std::vector<std::size_t>, D> cutFaces;
  if (crossRank) cutFaces = ComputeCutFaceCounts(grid, box);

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
    // Integer products keep axis permutations of the same box bit-identical,
    // so the axis tie-break below is not decided by floating-point rounding.
    std::size_t allocL = 1, allocR = 1, baseL = 1, baseR = 1;
    for (unsigned int d = 0; d < D; ++d) {
      const int nL = trimL.Hi[d] - trimL.Lo[d] + 1;
      const int nR = trimR.Hi[d] - trimR.Lo[d] + 1;
      baseL *= static_cast<std::size_t>(nL);
      baseR *= static_cast<std::size_t>(nR);
      allocL *= static_cast<std::size_t>(nL + 2 * ov);
      allocR *= static_cast<std::size_t>(nR + 2 * ov);
    }
    const double allocLD = static_cast<double>(allocL);
    const double allocRD = static_cast<double>(allocR);
    const double allocatedRatio =
        std::max(allocLD / lpD, allocRD / rpD) /
        ((allocLD + allocRD) / partsD);
    const double baseSum = static_cast<double>(baseL + baseR);
    const double overlapRatio =
        baseSum > 0
            ? (allocLD + allocRD - baseSum) / baseSum
            : 0.0;

    auto cacheAxisPenalty = [](const PartitionBox<D>& b) {
      const int xExt = b.Hi[0] - b.Lo[0] + 1;
      int otherExt = 0;
      for (unsigned int d = 1; d < D; ++d) {
        otherExt = std::max(otherExt, b.Hi[d] - b.Lo[d] + 1);
      }
      if (otherExt <= xExt || otherExt <= 0) return 0.0;
      return static_cast<double>(otherExt - xExt) /
             static_cast<double>(otherExt);
    };
    const double cacheAxisTerm =
        std::max(cacheAxisPenalty(trimL), cacheAxisPenalty(trimR));

    double crossCutRatio = 0.0;
    if (crossRank) {
      crossCutRatio =
          static_cast<double>(
              cutFaces[axis][static_cast<std::size_t>(c - box.Lo[axis])]) /
          activeFacesD;
    }

    out.Valid = true;
    out.Axis = axis;
    out.Cut = c;
    out.LeftParts = leftParts;
    out.Score = w.ActiveBalance * activeTerm +
                w.AllocatedBalance * allocatedRatio +
                w.Overlap * overlapRatio + w.CrossRankCut * crossCutRatio +
                params.CacheAxisWeight * cacheAxisTerm;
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

// Pure check of a block table and rank assignment: non-negative unique block
// ids and every block assigned to exactly one rank row.
template <typename T, unsigned int D>
bool ValidatePartitionLayout(
    const std::vector<BasicBlock<T, D>>& blocks,
    const std::vector<std::vector<int>>& rankBlocks,
    std::string* error = nullptr) {
  if (error != nullptr) error->clear();
  auto fail = [&](const char* message) {
    if (error != nullptr) *error = message;
    return false;
  };
  std::unordered_map<int, std::size_t> indexOfId;
  indexOfId.reserve(blocks.size());
  for (std::size_t i = 0; i < blocks.size(); ++i) {
    const int id = blocks[i].getBlockId();
    if (id < 0 || !indexOfId.emplace(id, i).second) {
      return fail("block ids must be non-negative and unique");
    }
  }
  if (!blocks.empty() && rankBlocks.empty()) {
    return fail("rank table is empty for a non-empty block set");
  }
  std::vector<std::uint8_t> seen(blocks.size(), 0);
  std::size_t assigned = 0;
  for (const std::vector<int>& row : rankBlocks) {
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
  if (assigned != blocks.size()) {
    return fail("some blocks are not assigned to any rank");
  }
  return true;
}

// Metrics of a block table and rank assignment.  Invalid layouts (incomplete
// or duplicate rank rows, overlapping or out-of-base blocks, uncovered active
// cells) fail loudly unless `error` is supplied, in which case the message is
// returned with the partial metrics.
template <typename T, unsigned int D>
PartitionMetrics MeasurePartitionLayout(
    const BasicBlock<T, D>& base, const std::vector<std::uint8_t>& active,
    const std::vector<BasicBlock<T, D>>& blocks,
    const std::vector<std::vector<int>>& rankBlocks, int overlap,
    const PartitionCostWeights& weights = {},
    std::string* error = nullptr) {
  if (error != nullptr) error->clear();
  PartitionMetrics m;
  auto fail = [&](const std::string& message) -> PartitionMetrics {
    if (error != nullptr) {
      *error = message;
      return m;
    }
    std::cerr << "[MeasurePartitionLayout]: " << message << std::endl;
    exit(1);
  };
  std::string assignmentError;
  if (!ValidatePartitionLayout(blocks, rankBlocks, &assignmentError)) {
    return fail(assignmentError);
  }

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

  std::vector<int> blockRank(blocks.size(), 0);
  if (!rankBlocks.empty()) {
    std::unordered_map<int, int> rankOfId;
    rankOfId.reserve(blocks.size());
    for (int r = 0; r < static_cast<int>(rankBlocks.size()); ++r) {
      for (int id : rankBlocks[static_cast<std::size_t>(r)]) {
        rankOfId.emplace(id, r);
      }
    }
    for (std::size_t bi = 0; bi < blocks.size(); ++bi) {
      blockRank[bi] = rankOfId.at(blocks[bi].getBlockId());
    }
  }

  const int ov = overlap < 0 ? 0 : overlap;
  const Vector<int, D> baseIdxMin = base.getIdxBlock().getMin();
  const Vector<int, D> baseMesh = base.getMesh();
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

  for (std::size_t bi = 0; bi < blocks.size(); ++bi) {
    const BasicBlock<T, D>& b = blocks[bi];
    const int r = blockRank[bi];
    const Vector<int, D> bMin = b.getIdxBlock().getMin();
    const Vector<int, D> mesh = b.getMesh();
    for (unsigned int d = 0; d < D; ++d) {
      if (bMin[d] < baseIdxMin[d] ||
          bMin[d] + mesh[d] > baseIdxMin[d] + baseMesh[d]) {
        return fail("block extends outside the base block");
      }
    }
    m.TotalBase += b.getN();
    m.RankBase[static_cast<std::size_t>(r)] += b.getN();
    const std::size_t allocated =
        ov > 0 ? b.getExtBlock(ov).getN() : b.getN();
    m.TotalAllocated += allocated;
    m.RankAllocated[static_cast<std::size_t>(r)] += allocated;
    m.RankBlockCount[static_cast<std::size_t>(r)] += 1;

    const int bx0 = mesh[0];
    const int by0 = mesh[1];
    const int bz0 = (D == 3) ? mesh[2] : 1;
    for (int z = 0; z < bz0; ++z) {
      for (int y = 0; y < by0; ++y) {
        for (int x = 0; x < bx0; ++x) {
          Vector<int, D> g;
          if constexpr (D == 2) {
            g[0] = bMin[0] - baseIdxMin[0] + x;
            g[1] = bMin[1] - baseIdxMin[1] + y;
          } else {
            g[0] = bMin[0] - baseIdxMin[0] + x;
            g[1] = bMin[1] - baseIdxMin[1] + y;
            g[2] = bMin[2] - baseIdxMin[2] + z;
          }
          const std::size_t id = cellId(g);
          if (ownerBlock[id] >= 0) {
            return fail("blocks overlap inside the base block");
          }
          ownerRank[id] = r;
          ownerBlock[id] = static_cast<int>(bi);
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
        if (r < 0 || r >= ranks) {
          return fail("an active cell is not covered by any block");
        }
        ++m.RankActive[static_cast<std::size_t>(r)];
        for (unsigned int d = 0; d < D; ++d) {
          Vector<int, D> nb = loc;
          nb[d] += 1;
          bool inside = true;
          for (unsigned int k = 0; k < D; ++k) {
            const int lim = (k == 0) ? nx : (k == 1 ? ny : nz);
            if (nb[k] < 0 || nb[k] >= lim) inside = false;
          }
          if (!inside) continue;
          const std::size_t nid = cellId(nb);
          if (!isActiveCell(nid)) continue;
          ++m.TotalActiveFaces;
          const int nr = ownerRank[nid];
          if (nr < 0 || nr >= ranks) {
            return fail("an active cell is not covered by any block");
          }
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
  auto buildPlan = [&](const PartitionParams& q) {
    PartitionPlan<T, D> plan;
    plan.RankBlocks.resize(static_cast<std::size_t>(q.Ranks));

    PartitionBox<D> root;
    for (unsigned int d = 0; d < D; ++d) {
      root.Lo[d] = 0;
      root.Hi[d] = base.getMesh()[d] - 1;
    }
    std::vector<std::pair<PartitionBox<D>, int>> leaves;
    SplitRankRegion(grid, q, root, 0, q.Ranks, leaves);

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
      if (rank >= 0 && rank < q.Ranks) {
        plan.RankBlocks[static_cast<std::size_t>(rank)].push_back(
            static_cast<int>(i));
      }
    }
    plan.Metrics = MeasurePartitionLayout(base, active, plan.Blocks,
                                          plan.RankBlocks, q.Overlap);
    return plan;
  };

  PartitionPlan<T, D> plan = buildPlan(p);
  // Shape preference is secondary to the G2 rank-load ceiling (1.05): retry
  // without it when it raises MaxActiveRatio above the ceiling.
  constexpr double kActiveRatioCeiling = 1.05;
  if (p.CacheAxisWeight != 0.0 &&
      plan.Metrics.MaxActiveRatio > kActiveRatioCeiling) {
    PartitionParams fallback = p;
    fallback.CacheAxisWeight = 0.0;
    PartitionPlan<T, D> fallbackPlan = buildPlan(fallback);
    if (fallbackPlan.Metrics.MaxActiveRatio < plan.Metrics.MaxActiveRatio) {
      plan = std::move(fallbackPlan);
    }
  }
  if (p.Verbose) {
    PrintPartitionMetrics(plan.Metrics, "PartitionPlanner");
  }
  return plan;
}

}  // namespace flbgeo
