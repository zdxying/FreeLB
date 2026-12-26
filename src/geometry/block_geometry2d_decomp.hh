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

// block_geometry2d_decomp.hh
// BlockGeometryHelper2D decomposition and optimization (included by block_geometry2d.hh)

#pragma once

#include "geometry/block_geometry2d.h"
#include "geometry/block_link_meta.h"
#include "parallel/comm_plan.h"
#include "data_struct/field.h"
#include "geometry/intp_stencil.h"
#include "geometry/aver_stencil.h"
#include "geometry/partition_planner.hh"

template <typename T>
void BlockGeometryHelper2D<T>::AdaptiveOptimization(int OptProcNum, int MaxProcNum,
                                                    bool enforce) {
  // check
  if (OptProcNum < 1) {
    std::cerr << "[BlockGeometryHelper2D<T>::AdaptiveOptimization]: OptProcNum < 1"
              << std::endl;
  }
  if (MaxProcNum == -1) {
    MaxProcNum = 2 * OptProcNum;
  }
  if (MaxProcNum < 1) {
    std::cerr << "[BlockGeometryHelper2D<T>::AdaptiveOptimization]: MaxProcNum < 1"
              << std::endl;
  }
  // get new basic blocks
  std::vector<BasicBlock<T, 2>> &BasicBlocks = getAllBasicBlocks();
  // vector store stddev of each optimization scheme
  std::vector<T> StdDevs;
  int minProcNum = std::min(OptProcNum, static_cast<int>(BasicBlocks.size()));
  int maxProcNum = std::max(MaxProcNum, static_cast<int>(BasicBlocks.size()));
  for (int i = minProcNum; i <= maxProcNum; ++i) {
    // buffer vector copied from BasicBlocks
    std::vector<BasicBlock<T, 2>> Blocks = BasicBlocks;
    Optimize(Blocks, i, enforce);
    StdDevs.push_back(ComputeBlockNStdDev(Blocks));
  }
  // find shcemes with minimum stddev
  std::vector<int> bestSchemesvec;
  T minStdDev = StdDevs[0];
  bestSchemesvec.push_back(minProcNum);
  for (std::size_t i = 1; i < StdDevs.size(); ++i) {
    if (StdDevs[i] < minStdDev) {
      minStdDev = StdDevs[i];
      bestSchemesvec.clear();
      bestSchemesvec.push_back(i + minProcNum);
    } else if (StdDevs[i] == minStdDev) {
      bestSchemesvec.push_back(i + minProcNum);
    }
  }
  // find the best shceme, which is closest to OptProcNum
  int bestScheme = bestSchemesvec[0];
  int minDiff = std::abs(bestScheme - OptProcNum);
  for (int scheme : bestSchemesvec) {
    int diff = std::abs(scheme - OptProcNum);
    if (diff < minDiff) {
      minDiff = diff;
      bestScheme = scheme;
    }
  }
  // apply the best scheme
  Optimize(bestScheme, enforce);
  MPI_RANK(0)
  std::cout << "Optimization result: " << BasicBlocks.size()
            << " Blocks with stdDev: " << minStdDev << std::endl;
}

template <typename T>
void BlockGeometryHelper2D<T>::Optimize(int ProcessNum, bool enforce) {
  Optimize(getAllBasicBlocks(), ProcessNum, enforce);
}

template <typename T>
void BlockGeometryHelper2D<T>::Optimize(std::vector<BasicBlock<T, 2>> &Blocks,
                                        int ProcessNum, bool enforce) {
  // get total number of points
  std::size_t Total = 0;
  for (const BasicBlock<T, 2> &block : Blocks) {
    Total += block.getN();
  }
  // get number of points per process
  std::size_t NumPerProcess = Total / ProcessNum;

  // divide large blocks
  // T threshold = static_cast<T>(ProcessNum) / size;
  // buffer vector to store new blocks
  std::vector<BasicBlock<T, 2>> NewBasicBlocks;
  // iterate through all blocks
  typename std::vector<BasicBlock<T, 2>>::iterator it = Blocks.begin();

  if (enforce && Blocks.size() < static_cast<std::size_t>(ProcessNum)) {
    // sort blocks by number of points, large blocks first
    std::sort(Blocks.begin(), Blocks.end(),
              [](const BasicBlock<T, 2> &a, const BasicBlock<T, 2> &b) {
                return a.getN() > b.getN();
              });
    // make size = ProcessNum
    std::size_t count = Blocks.size();
    while (count < static_cast<std::size_t>(ProcessNum) && it != Blocks.end()) {
      T ratio = std::round(static_cast<T>(it->getN()) / NumPerProcess);
      int part = static_cast<int>(ratio);
      if (ratio < 2) {
        part = 2;
      }
      // divide block
      DivideBlock2D(*it, part, NewBasicBlocks);
      // remove block
      it = Blocks.erase(it);
      count += part - 1;
    }
  } else {
    while (it != Blocks.end()) {
      T ratio = std::round(static_cast<T>(it->getN()) / NumPerProcess);
      if (ratio >= 2) {
        // divide block
        DivideBlock2D(*it, static_cast<int>(ratio), NewBasicBlocks);
        // remove block
        it = Blocks.erase(it);
      } else {
        ++it;
      }
    }
  }
  // insert new blocks
  Blocks.insert(Blocks.end(), NewBasicBlocks.begin(), NewBasicBlocks.end());
  // update block id
  for (std::size_t i = 0; i < Blocks.size(); ++i) {
    Blocks[i].setBlockId(i);
  }
  InvalidateBlockIndexPtrs();
}

// --- partition planner integration ---

template <typename T>
std::vector<std::uint8_t> BlockGeometryHelper2D<T>::BuildActiveMask() {
  std::vector<std::uint8_t> active(static_cast<std::size_t>(_BaseBlock.getN()), 1);
  return active;
}

template <typename T>
flbgeo::PartitionMetrics BlockGeometryHelper2D<T>::MeasurePartition(
    int overlap, bool verbose) {
  const std::vector<std::uint8_t> active = BuildActiveMask();
  const int ov = overlap < 0 ? _Overlap : overlap;
  flbgeo::PartitionMetrics metrics = flbgeo::MeasurePartitionLayout(
      _BaseBlock, active, getAllBasicBlocks(), getAllBlockIndices(), ov);
  if (verbose) {
    IF_MPI_RANK(0) { flbgeo::PrintPartitionMetrics(metrics, "MeasurePartition"); }
  }
  return metrics;
}

template <typename T>
flbgeo::PartitionPlan<T, 2> BlockGeometryHelper2D<T>::PlanPartition(
    flbgeo::PartitionParams params) {
  if (params.Ranks < 1) params.Ranks = mpi().getSize();
  if (params.Threads < 1) params.Threads = 1;
  if (params.Overlap < 0) params.Overlap = _Overlap;
  const bool verbose = params.Verbose;
  params.Verbose = false;
  const std::vector<std::uint8_t> active = BuildActiveMask();
  flbgeo::PartitionPlan<T, 2> plan =
      flbgeo::PlanPartition<T, 2>(_BaseBlock, active, params);
  if (verbose) {
    IF_MPI_RANK(0) {
      flbgeo::PrintPartitionMetrics(plan.Metrics, "PartitionPlanner");
    }
  }
  return plan;
}

template <typename T>
void BlockGeometryHelper2D<T>::ApplyPartitionPlan(
    const flbgeo::PartitionPlan<T, 2>& plan) {
  std::string error;
  if (!flbgeo::ValidatePartitionPlanAssignment(plan, mpi().getSize(), &error)) {
    std::cerr << "[ApplyPartitionPlan]: invalid partition plan: " << error
              << std::endl;
    exit(1);
  }

  std::unordered_map<int, int> newIdOfOldId;
  newIdOfOldId.reserve(plan.Blocks.size());
  for (std::size_t i = 0; i < plan.Blocks.size(); ++i) {
    newIdOfOldId.emplace(plan.Blocks[i].getBlockId(), static_cast<int>(i));
  }
  std::vector<std::vector<int>> normalized(plan.RankBlocks.size());
  for (std::size_t r = 0; r < plan.RankBlocks.size(); ++r) {
    for (int id : plan.RankBlocks[r]) {
      normalized[r].push_back(newIdOfOldId.at(id));
    }
  }

  std::vector<BasicBlock<T, 2>>& blocks = getAllBasicBlocks();
  blocks = plan.Blocks;
  for (std::size_t i = 0; i < blocks.size(); ++i) {
    blocks[i].setBlockId(static_cast<int>(i));
  }
  // Planner blocks are level 0; do not keep a stale refined level for
  // BlockGeometry construction.
  _MaxLevel = 0;
  std::vector<std::vector<int>>& oldIndices = getAllOldBlockIndices();
  oldIndices.clear();
  _IndexExchanged = !_IndexExchanged;
  std::vector<std::vector<int>>& indices = getAllBlockIndices();
  indices = normalized;
  InvalidateBlockIndexPtrs();
  std::vector<std::vector<BasicBlock<T, 2>*>>& ptrs = getAllBlockIndexPtrs();
  ptrs.resize(indices.size());
  for (std::size_t r = 0; r < indices.size(); ++r) {
    ptrs[r].clear();
    for (int id : indices[r]) {
      ptrs[r].push_back(&blocks[static_cast<std::size_t>(id)]);
    }
  }
#ifdef MPI_ENABLED
  SetupMPINbrs();
#endif
}

template <typename T>
flbgeo::PartitionMetrics BlockGeometryHelper2D<T>::RankFirstDecomposition(
    flbgeo::PartitionParams params, bool verbose) {
  const bool print = verbose || params.Verbose;
  params.Verbose = false;
  flbgeo::PartitionPlan<T, 2> plan = PlanPartition(params);
  ApplyPartitionPlan(plan);
  if (print) {
    IF_MPI_RANK(0) {
      flbgeo::PrintPartitionMetrics(plan.Metrics, "RankFirstDecomposition");
    }
  }
  return plan.Metrics;
}
