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

// partition_types.h
// Shared types for geometry-driven block partition planning and metrics.

#pragma once

#include <cstddef>
#include <iostream>
#include <vector>

#include "geometry/basic_geometry.h"

namespace flbgeo {

// Canonical surrogate cost weights used by ComputePartitionCost() and
// MeasurePartitionLayout().  PartitionParams::Weights reuses these fields for
// local cut search without changing the reported Metrics.Cost yardstick.
struct PartitionCostWeights {
  double ActiveBalance = 1.0;
  double AllocatedBalance = 0.25;
  double Overlap = 0.5;
  double CrossRankCut = 0.5;
  double BlockOverhead = 0.05;
};

// Parameters of the rank-first partition planner.  Overlap < 0 means "use the
// helper's overlap" (standalone PlanPartition uses 1); Threads is the target
// number of blocks per rank.  Ranks < 1 selects mpi().getSize() in the
// BlockGeometryHelper entry points; standalone PlanPartition maps it to 1.
struct PartitionParams {
  int Ranks = 0;
  int Threads = 1;
  int Overlap = -1;
  // Search weights of local cut estimates; Metrics.Cost always uses the
  // canonical default weights so layouts remain directly comparable.
  PartitionCostWeights Weights;
  // Soft cap on rank-level active overload above the global per-rank mean and
  // its quadratic penalty coefficient: linear ActiveBalance behaviour is
  // unchanged up to (1 + ActiveBalanceCap).  Penalty 0 gives pure linear.
  double ActiveBalanceCap = 0.03;
  double ActiveBalancePenalty = 200.0;
  // MaxCutCandidates < 1 evaluates every cut position along each axis; a larger
  // value samples at most MaxCutCandidates coarse positions per axis.
  int MaxCutCandidates = 128;
  // Number of best coarse candidates per axis whose stride neighbourhood is
  // searched exhaustively when the coarse stride is greater than 1.
  int CutRefineTop = 4;
  // Search-only preference for child boxes whose contiguous x extent is the
  // longest axis.  Each child contributes max(0, max(y,z) - x) / max extent,
  // and the cut takes the worse child; 0 disables the term.  Not part of the
  // canonical Metrics.Cost so layouts stay comparable across settings.
  double CacheAxisWeight = 0.03;
  bool Verbose = false;
};

struct PartitionMetrics {
  int Ranks = 0;
  int Blocks = 0;
  std::size_t TotalActive = 0;
  std::size_t TotalBase = 0;
  std::size_t TotalAllocated = 0;
  std::size_t MaxRankActive = 0;
  std::size_t MinRankActive = 0;
  std::size_t MaxRankAllocated = 0;
  std::size_t MinRankAllocated = 0;
  std::size_t MaxRankBase = 0;
  std::size_t CrossRankFaces = 0;
  std::size_t SameRankBlockFaces = 0;
  std::size_t TotalActiveFaces = 0;
  double MaxActiveRatio = 0;
  double MaxAllocatedRatio = 0;
  double MaxBaseRatio = 0;
  double ActiveStdDev = 0;
  double OverlapRatio = 0;
  double CrossRankCutRatio = 0;
  int MaxBlocksPerRank = 0;
  double Cost = 0;
  std::vector<std::size_t> RankActive;
  std::vector<std::size_t> RankAllocated;
  std::vector<std::size_t> RankBase;
  std::vector<int> RankBlockCount;
};

template <typename T, unsigned int D>
struct PartitionPlan {
  std::vector<BasicBlock<T, D>> Blocks;
  std::vector<std::vector<int>> RankBlocks;
  PartitionMetrics Metrics;
};

inline double ComputePartitionCost(
    const PartitionMetrics& m, const PartitionCostWeights& w = {}) {
  const double blockOverhead =
      m.MaxBlocksPerRank > 1 ? double(m.MaxBlocksPerRank - 1) : 0.;
  return w.ActiveBalance * m.MaxActiveRatio +
         w.AllocatedBalance * m.MaxAllocatedRatio +
         w.Overlap * m.OverlapRatio +
         w.CrossRankCut * m.CrossRankCutRatio +
         w.BlockOverhead * blockOverhead;
}

inline void PrintPartitionMetrics(const PartitionMetrics& m,
                                  const char* tag = nullptr) {
  if (tag != nullptr) std::cout << "[" << tag << "]\n";
  std::cout << "  Ranks: " << m.Ranks << ", Blocks: " << m.Blocks
            << ", MaxBlocksPerRank: " << m.MaxBlocksPerRank << "\n"
            << "  Active: " << m.TotalActive << ", Base: " << m.TotalBase
            << ", Allocated: " << m.TotalAllocated << "\n"
            << "  Active max/mean: " << m.MaxActiveRatio
            << ", stddev: " << m.ActiveStdDev << "\n"
            << "  Allocated max/mean: " << m.MaxAllocatedRatio
            << ", base max/mean: " << m.MaxBaseRatio
            << ", overlap: " << m.OverlapRatio << "\n"
            << "  Cross-rank cut faces: " << m.CrossRankFaces << "/"
            << m.TotalActiveFaces << " (" << m.CrossRankCutRatio << ")\n"
            << "  Same-rank block faces: " << m.SameRankBlockFaces << "\n"
            << "  Cost: " << m.Cost << std::endl;
}

}  // namespace flbgeo
