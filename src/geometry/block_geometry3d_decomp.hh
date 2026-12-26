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

// block_geometry3d_decomp.hh
// BlockGeometryHelper3D decomposition and optimization (included by block_geometry3d.hh)

#pragma once

#include <iomanip>
#include <algorithm>
#include <limits>

#include "geometry/block_geometry3d.h"
#include "geometry/block_link_meta.h"
#include "parallel/comm_plan.h"
#include "geometry/intp_stencil.h"
#include "geometry/aver_stencil.h"
#include "geometry/voxel_geometry.h"
#include "geometry/partition_planner.hh"

template <typename T>
void BlockGeometryHelper3D<T>::AdaptiveOptimization(int OptProcNum, int MaxProcNum,
                                                    bool enforce) {
  // check
  if (OptProcNum < 1) {
    std::cerr << "[BlockGeometryHelper3D<T>::AdaptiveOptimization]: OptProcNum < 1"
              << std::endl;
  }
  if (MaxProcNum == -1) {
    MaxProcNum = 2 * OptProcNum;
  }
  if (MaxProcNum < 1) {
    std::cerr << "[BlockGeometryHelper3D<T>::AdaptiveOptimization]: MaxProcNum < 1"
              << std::endl;
  }
  // get new basic blocks
  std::vector<BasicBlock<T, 3>> &BasicBlocks = getAllBasicBlocks();
  // vector store stddev of each optimization scheme
  std::vector<T> StdDevs;
  int minProcNum = std::min(OptProcNum, static_cast<int>(BasicBlocks.size()));
  int maxProcNum = std::max(MaxProcNum, static_cast<int>(BasicBlocks.size()));
  for (int i = minProcNum; i <= maxProcNum; ++i) {
    // buffer vector copied from BasicBlocks
    std::vector<BasicBlock<T, 3>> Blocks = BasicBlocks;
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
  std::cout << "[BlockGeometryHelper3D<T>::AdaptiveOptimization]:\n"
            << "  BlockNum: " << BasicBlocks.size() << " with stdDev: " << minStdDev << std::endl;
}

template <typename T>
void BlockGeometryHelper3D<T>::Optimize(int ProcessNum, bool enforce, bool info) {
  Optimize(getAllBasicBlocks(), ProcessNum, enforce);
  if (info) {
    MPI_RANK(0)
    std::cout << "[BlockGeometryHelper3D<T>::Optimize]:\n"
              << "  BlockNum: " << getAllBasicBlocks().size() 
              << " with stdDev: " << ComputeBlockNStdDev(getAllBasicBlocks()) << std::endl;
  }
}

template <typename T>
void BlockGeometryHelper3D<T>::Optimize(std::vector<BasicBlock<T, 3>> &Blocks,
                                        int ProcessNum, bool enforce) {
  // get total number of points
  std::size_t Total = 0;
  for (const BasicBlock<T, 3> &block : Blocks) {
    Total += block.getN();
  }
  // get number of points per process
  std::size_t NumPerProcess = Total / ProcessNum;

  // divide large blocks
  // T threshold = static_cast<T>(ProcessNum) / size;
  // buffer vector to store new blocks
  std::vector<BasicBlock<T, 3>> NewBasicBlocks;
  // iterate through all blocks
  typename std::vector<BasicBlock<T, 3>>::iterator it = Blocks.begin();

  // [enforce] will try to divide blocks into ProcessNum parts
  // but will NOT divide blocks with number of cells less than NumPerProcess
  if (enforce && Blocks.size() < static_cast<std::size_t>(ProcessNum)) {
    // sort blocks in descending order based on the number of cells
    std::sort(Blocks.begin(), Blocks.end(),
              [](const BasicBlock<T, 3> &a, const BasicBlock<T, 3> &b) {
                return a.getN() > b.getN();
              });
    // make size = ProcessNum
    std::size_t count = Blocks.size();
    while (count < static_cast<std::size_t>(ProcessNum) && it != Blocks.end()) {
      T ratio = static_cast<T>(it->getN()) / NumPerProcess;
      if (ratio <= T{1}) { break; }
      int part = static_cast<int>(ratio);
      if (ratio <= T{2}) { part = 2; }
      if ((count + part - 1) > static_cast<std::size_t>(ProcessNum)) {
        part = ProcessNum - count + 1;
      }
      if (part == 1) { break; }
      // divide block
      DivideBlock3D(*it, part, NewBasicBlocks);
      // remove block
      it = Blocks.erase(it);
      count += part - 1;
    }
  } else {
    while (it != Blocks.end()) {
      T ratio = std::round(static_cast<T>(it->getN()) / NumPerProcess);
      if (ratio >= T{2}) {
        // divide block
        DivideBlock3D(*it, static_cast<int>(ratio), NewBasicBlocks);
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

// only for movable neighbor blocks with face overlap
struct FaceNbrInfo {
  // neighbor block id
  std::size_t NbrBlockId;
  // neighbor direction
  NbrDirection Direction;
  // is face movable
  bool Movable;

  FaceNbrInfo(std::size_t id, NbrDirection dir) : NbrBlockId(id), Direction(dir), Movable(false) {}
  FaceNbrInfo(std::size_t id, NbrDirection dir, bool movable) : NbrBlockId(id), Direction(dir), Movable(movable) {}
};

template <typename T>
void buildFaceNbrInfosImpl(const std::vector<BasicBlock<T, 3>> &Blocks,
                       std::vector<std::vector<FaceNbrInfo>> &NbrInfos) {
  if (Blocks.size() == 1) return;
  NbrInfos.clear();
  NbrInfos.resize(Blocks.size(), std::vector<FaceNbrInfo>{});

  // build NbrInfos
  for (std::size_t iblock = 0; iblock < Blocks.size(); ++iblock) {
    std::vector<FaceNbrInfo> &NbrInfo = NbrInfos[iblock];
    NbrInfo.clear();

    const BasicBlock<T, 3> &block = Blocks[iblock];
    for (std::size_t jblock = 0; jblock < Blocks.size(); ++jblock) {
      if (iblock == jblock) continue;

      const BasicBlock<T, 3> &nblock = Blocks[jblock];
      if (block.whichNbrType(nblock) == 3) {
        // has face neighbor
        NbrDirection dir = getFaceNbrDirection(block.whichFace(nblock));
        // check if the face is movable
        AABB<T, 3> face = block.getFace(dir);
        AABB<T, 3> nface = nblock.getFace(getOpposite(dir));
        if (util::Vectorfpequal(face.getMin(), nface.getMin()) &&
            util::Vectorfpequal(face.getMax(), nface.getMax())) {
          // if 2 blocks sharing the same face
          NbrInfo.emplace_back(jblock, dir, true);
        } else {
          NbrInfo.emplace_back(jblock, dir, false);
        }
      }
    }
  }
}
template <typename T>
void buildFaceNbrInfos(std::vector<BasicBlock<T, 3>> &Blocks,
                       std::vector<std::vector<FaceNbrInfo>> &NbrInfos) {
  if (Blocks.size() == 1) return;
  // build NbrInfos
  buildFaceNbrInfosImpl(Blocks, NbrInfos);
  // Drop blocks with no face neighbour (possible after RemoveUnusedCells()),
  // then rebuild the block ids and neighbour infos.
  bool removed = true;
  while (removed) {
    removed = false;
    typename std::vector<BasicBlock<T, 3>>::iterator it = Blocks.begin();
    while (it != Blocks.end()) {
      if (NbrInfos[it->getBlockId()].empty()) {
        it = Blocks.erase(it);
        removed = true;
      } else {
        ++it;
      }
    }
    // if removed, rebuild block index and NbrInfos
    if (removed) {
      for (std::size_t i = 0; i < Blocks.size(); ++i) Blocks[i].setBlockId(i);
      buildFaceNbrInfosImpl(Blocks, NbrInfos);
    }
  }
}

// this will try to make the number of cells in the base block as close to the bestN as possible
template <typename T>
void AdjustAdjacentBlockSize(BasicBlock<T, 3>& base, BasicBlock<T, 3>& nbr, std::size_t bestN, NbrDirection direction) {
  const int baseNx = base.getNx();
  const int baseNy = base.getNy();
  const int baseNz = base.getNz();
  // delta > 0, base: shrink, nbr: expand
  // delta < 0, base: expand, nbr: shrink
  const int delta = base.getN() - bestN;
  if (delta == 0) return;

  const int nbrNx = nbr.getNx();
  const int nbrNy = nbr.getNy();
  const int nbrNz = nbr.getNz();

  int shift{};
  if (util::isFlag(direction, NbrDirection::XN | NbrDirection::XP)) {
    shift = static_cast<int>(std::round(T(delta) / (baseNy * baseNz)));
    if (shift == 0) return;
    if (shift < 0 && nbrNx + shift < 2) return;
  } else if (util::isFlag(direction, NbrDirection::YN | NbrDirection::YP)) {
    shift = static_cast<int>(std::round(T(delta) / (baseNx * baseNz)));
    if (shift == 0) return;
    if (shift < 0 && nbrNy + shift < 2) return;
  } else if (util::isFlag(direction, NbrDirection::ZN | NbrDirection::ZP)) {
    shift = static_cast<int>(std::round(T(delta) / (baseNx * baseNy)));
    if (shift == 0) return;
    if (shift < 0 && nbrNz + shift < 2) return;
  }

  base.resize(-shift, direction);
  nbr.resize(shift, getOpposite(direction));
}

// this will try to make the number of cells in the input 2 blocks as close as possible
template <typename T>
void AdjustAdjacentBlockSize(BasicBlock<T, 3>& base, BasicBlock<T, 3>& nbr, NbrDirection direction) {
  const int baseNx = base.getNx();
  const int baseNy = base.getNy();
  const int baseNz = base.getNz();
  // delta > 0, base: shrink, nbr: expand
  // delta < 0, base: expand, nbr: shrink
  const int delta = base.getN() + nbr.getN() - 2 * base.getN();
  if (delta == 0) return;

  const int nbrNx = nbr.getNx();
  const int nbrNy = nbr.getNy();
  const int nbrNz = nbr.getNz();

  int shift{};
  if (util::isFlag(direction, NbrDirection::XN | NbrDirection::XP)) {
    shift = static_cast<int>(std::round(T(delta) / (baseNy * baseNz)));
    if (shift == 0) return;
    if (shift > 0 && baseNx - shift < 2) return;
    if (shift < 0 && nbrNx + shift < 2) return;
  } else if (util::isFlag(direction, NbrDirection::YN | NbrDirection::YP)) {
    shift = static_cast<int>(std::round(T(delta) / (baseNx * baseNz)));
    if (shift == 0) return;
    if (shift > 0 && baseNy - shift < 2) return;
    if (shift < 0 && nbrNy + shift < 2) return;
  } else if (util::isFlag(direction, NbrDirection::ZN | NbrDirection::ZP)) {
    shift = static_cast<int>(std::round(T(delta) / (baseNx * baseNy)));
    if (shift == 0) return;
    if (shift > 0 && baseNz - shift < 2) return;
    if (shift < 0 && nbrNz + shift < 2) return;
  }

  base.resize(-shift, direction);
  nbr.resize(shift, getOpposite(direction));
}

// this will adjust the block size of the input 2 blocks in [dir] by [step](usually small integer)
template <typename T>
void AdjustAdjacentBlockSize_byStep(BasicBlock<T, 3>& base, BasicBlock<T, 3>& nbr, std::size_t bestN,
  NbrDirection direction, int step = 1) {

  const int baseNx = base.getNx();
  const int baseNy = base.getNy();
  const int baseNz = base.getNz();
  // delta > 0, base: shrink, nbr: expand
  // delta < 0, base: expand, nbr: shrink
  const int delta = base.getN() - bestN;
  if (delta == 0) return;
  if (delta < 0) step = -step;

  const int nbrNx = nbr.getNx();
  const int nbrNy = nbr.getNy();
  const int nbrNz = nbr.getNz();

  if (util::isFlag(direction, NbrDirection::XN | NbrDirection::XP)) {
    if (step > 0 && baseNx - step < 2) return;
    if (step < 0 && nbrNx + step < 2) return;
  } else if (util::isFlag(direction, NbrDirection::YN | NbrDirection::YP)) {
    if (step > 0 && baseNy - step < 2) return;
    if (step < 0 && nbrNy + step < 2) return;
  } else if (util::isFlag(direction, NbrDirection::ZN | NbrDirection::ZP)) {
    if (step > 0 && baseNz - step < 2) return;
    if (step < 0 && nbrNz + step < 2) return;
  }

  base.resize(-step, direction);
  nbr.resize(step, getOpposite(direction));
}

// Blocks[id] will be merged into Blocks[NbrId]
// note that MergeBlock() will NOT update NbrInfos
template <typename T>
bool MergeBlock(std::vector<BasicBlock<T, 3>> &Blocks, 
  std::vector<std::vector<FaceNbrInfo>>& NbrInfos, std::vector<FaceNbrInfo>& IdNbrInfo, std::size_t id, std::size_t NbrId) {
  // find which face is shared by Blocks[id] and Blocks[NbrId]
  NbrDirection dir{};
  for (const FaceNbrInfo &info : NbrInfos[NbrId]) {
    if (info.NbrBlockId == id) {
      dir = info.Direction;
      break;
    }
  }
  // check if the merge operation could be performed
  BasicBlock<T, 3> &smallblock = Blocks[id];
  BasicBlock<T, 3> &nblock = Blocks[NbrId];
  AABB<T, 3> smallface = smallblock.getFace(getOpposite(dir));
  AABB<T, 3> nface = nblock.getFace(dir);
  if (isInside(smallface, nface)) {
    // this is a test block buffer to check if the resize is valid
    BasicBlock<T, 3> nblock_buffer = nblock;
    // adjust block size along dir
    if (util::isFlag(dir, NbrDirection::XN | NbrDirection::XP)) {
      nblock_buffer.resize(Blocks[id].getNx(), dir);
    } else if (util::isFlag(dir, NbrDirection::YN | NbrDirection::YP)) {
      nblock_buffer.resize(Blocks[id].getNy(), dir);
    } else if (util::isFlag(dir, NbrDirection::ZN | NbrDirection::ZP)) {
      nblock_buffer.resize(Blocks[id].getNz(), dir);
    }
    // check if the resize is valid: use overlapped criteria
    bool valid = true;
    for (const BasicBlock<T, 3> &block : Blocks) {
      if (block.getBlockId() == int(id) || block.getBlockId() == int(NbrId)) continue;
      if (isOverlapped(nblock_buffer, block)) valid = false;
    }
    if (valid) {
      // perform resize
      nblock = nblock_buffer;
      return true;
    }
  }
  // if not inside or resize is invalid:
  // erase Blocks[NbrId] from nbr list of Blocks[id]
  typename std::vector<FaceNbrInfo>::iterator it = IdNbrInfo.begin();
  while (it != IdNbrInfo.end()) {
    if (it->NbrBlockId == NbrId) it = IdNbrInfo.erase(it);
    else ++it;
  }
  if (IdNbrInfo.empty()) return false;
  // find another neighbor block
  std::size_t NbrIdx = IdNbrInfo[0].NbrBlockId;
  std::size_t minN = Blocks[NbrIdx].getN();
  for (const FaceNbrInfo &info : IdNbrInfo) {
    std::size_t nid = info.NbrBlockId;
    if (Blocks[nid].getN() < minN) {
      NbrIdx = nid;
      minN = Blocks[nid].getN();
    }
  }
  // recursively merge Blocks[id] into Blocks[NbrIdx]
  return MergeBlock(Blocks, NbrInfos, IdNbrInfo, id, NbrIdx);
}

template <typename T>
void MergeSmallBlocks(std::vector<BasicBlock<T, 3>> &Blocks, 
  std::vector<std::vector<FaceNbrInfo>>& NbrInfos, T threshold = T{0.25}) {
  // get total number of cells
  std::size_t Total{};
  for (const BasicBlock<T, 3> &block : Blocks) {
    Total += block.getN();
  }
  // get number of cells per process
  std::size_t AverageN = Total / Blocks.size();
  std::size_t thN = static_cast<std::size_t>(AverageN * threshold);
  // iterate through all blocks and find small blocks, N < AverageN * threshold
  // smallblocks will be erased and merged into neighbor blocks with the least cells
  typename std::vector<BasicBlock<T, 3>>::iterator it = Blocks.begin();
  while (it != Blocks.end()) {
    if (it->getN() <= thN) {
      // find the neighbor block with the least cells
      std::size_t id = it->getBlockId();
      std::size_t NbrId = NbrInfos[id][0].NbrBlockId;
      std::size_t minN = Blocks[NbrId].getN();
      for (const FaceNbrInfo &info : NbrInfos[id]) {
        std::size_t nid = info.NbrBlockId;
        if (Blocks[nid].getN() < minN) {
          NbrId = nid;
          minN = Blocks[nid].getN();
        }
      }
      // merge small block into the neighbor block
      std::vector<FaceNbrInfo> IdNbrInfo = NbrInfos[id];
      bool merged = MergeBlock(Blocks, NbrInfos, IdNbrInfo, id, NbrId);
      if (merged) {
        // remove small block
        it = Blocks.erase(it);
        // update block id
        for (std::size_t i = 0; i < Blocks.size(); ++i) {
          Blocks[i].setBlockId(i);
        }
        // update NbrInfos
        buildFaceNbrInfos(Blocks, NbrInfos);
      } else {
        ++it;
      }
    } else {
      ++it;
    }
  }
}

template <typename T>
void ForcedMergeSmallBlocks(std::vector<BasicBlock<T, 3>> &Blocks, 
  std::vector<std::vector<FaceNbrInfo>>& NbrInfos, int TargetBlockNum) {
  if (Blocks.size() <= static_cast<std::size_t>(TargetBlockNum)) return;
  // sort blocks in ascending order based on the number of cells
  std::sort(Blocks.begin(), Blocks.end(),
            [](const BasicBlock<T, 3> &a, const BasicBlock<T, 3> &b) {
              return a.getN() < b.getN();
            });
  // DO NOT Forget to update block id and NbrInfos
  for (std::size_t i = 0; i < Blocks.size(); ++i) {
    Blocks[i].setBlockId(i);
  }
  buildFaceNbrInfos(Blocks, NbrInfos);
  // merge small blocks
  typename std::vector<BasicBlock<T, 3>>::iterator it = Blocks.begin();
  while (Blocks.size() > static_cast<std::size_t>(TargetBlockNum) && it != Blocks.end()) {
    std::size_t id = it->getBlockId();
    std::size_t NbrId = NbrInfos[id][0].NbrBlockId;
    std::size_t minN = Blocks[NbrId].getN();
    for (const FaceNbrInfo &info : NbrInfos[id]) {
      std::size_t nid = info.NbrBlockId;
      if (Blocks[nid].getN() < minN) {
        NbrId = nid;
        minN = Blocks[nid].getN();
      }
    }
    // merge small block into the neighbor block
    std::vector<FaceNbrInfo> IdNbrInfo = NbrInfos[id];
    bool merged = MergeBlock(Blocks, NbrInfos, IdNbrInfo, id, NbrId);
    if (merged) {
      // remove small block
      it = Blocks.erase(it);
      // update block id
      for (std::size_t i = 0; i < Blocks.size(); ++i) {
        Blocks[i].setBlockId(i);
      }
      // update NbrInfos
      buildFaceNbrInfos(Blocks, NbrInfos);
    } else {
      ++it;
    }
  }
}


template <typename T>
T BlockGeometryHelper3D<T>::IterateAndOptimizeImp(int ProcNum, int BlockCellLen) {
  // ------ create blocks and remove unused cells ------
  // 1. initialize BlockGeometryHelper3D with BlockCellLen
  //    blockcells will be tagged with _FlagField instead of _Reader
  //    make sure that _FlagField is initialized before calling this function
  Init(BlockCellLen);
  // 2. create blocks
  CreateBlocks(true, false);
  // if (_Ext != 0) AddVoidCellLayer(*_Reader, false);
  // 3. remove unused cells using _FlagField
  RemoveUnusedCells(std::uint8_t{1}, false);
  //    build face neighbor infos for current BlockCellLen
  std::vector<std::vector<FaceNbrInfo>> NbrInfos;
  std::vector<BasicBlock<T, 3>> &Blocks = getAllBasicBlocks();
  
  // ------ divide-merge loop ------
  T maxRatio = T{2};
  T minRatio = T{0.1};
  int iter{};
  while (maxRatio > T{1.2} && minRatio < T{0.5} && iter < 100) {
    ++iter;
  // 4. divide blocks into ProcNum parts, but will NOT enforce exactly ProcNum parts
  //    even if the Blocks.size() > ProcNum, when one block has number of cells more than twice of the average
  //    it will be divided into x parts, x = std::round(block.getN() / average)
    Optimize(ProcNum, false, false);
  //    update block id before building NbrInfos
    for (std::size_t i = 0; i < Blocks.size(); ++i) Blocks[i].setBlockId(i);
    buildFaceNbrInfos(Blocks, NbrInfos);
  // 5. merge small blocks, use default threshold = 0.125
  //    this step mainly aims to eleminate small blocks created in step 2: CreateBlocks()
  //    if Blocks.size() > ProcNum, ForcedMergeSmallBlocks() will enforce exactly ProcNum parts
  //    otherwise, MergeSmallBlocks() will not enforce exactly ProcNum parts, instead, this will be done in step 6
    if (Blocks.size() > static_cast<std::size_t>(ProcNum)) 
      ForcedMergeSmallBlocks(Blocks, NbrInfos, ProcNum);
    else
      MergeSmallBlocks(Blocks, NbrInfos);
    InvalidateBlockIndexPtrs();
  // 6. divide blocks again, this time enforce exactly ProcNum parts
    Optimize(ProcNum, true, false);
  //    and remove unused cells using _FlagField
    RemoveUnusedCells(std::uint8_t{1}, false);
  //    get max and min ratio
    if (Blocks.size() != static_cast<std::size_t>(ProcNum)) continue;
    std::size_t Total{};
    for (const BasicBlock<T, 3> &block : Blocks) Total += block.getN();
    std::size_t AverageN = Total / ProcNum;
    for (const BasicBlock<T, 3> &block : Blocks) {
      T ratio = static_cast<T>(block.getN()) / AverageN;
      maxRatio = std::max(maxRatio, ratio);
      minRatio = std::min(minRatio, ratio);
    }
  }

  // ------ load optimization ------
  // 7. do load optimization, this will go beyond the limit of blockcells 
  //    and try to make the number of cells in each block as close as possible
  LoadOptimization(500, 0.01, false);
  // 8. get stdDev
  return ComputeBlockNStdDev(Blocks);
}

template <typename T>
void BlockGeometryHelper3D<T>::IterateAndOptimize(int ProcNum, int MinBlockCellLen, int MaxBlockCellLen, bool stepinfo) {
  T stdDev = std::numeric_limits<T>::max();
  int bestBlockCellLen = MinBlockCellLen;
  IF_MPI_RANK(0) {
    std::cout << "[BlockGeometryHelper3D<T>::IterateAndOptimize]:\n"
              << "  min BlockCellLen: " << MinBlockCellLen << ", max BlockCellLen: " << MaxBlockCellLen << std::endl;
    if (stepinfo) {
      std::cout << "  BlockCellLen | StdDev" << std::endl;
    }
  }
  // iterate all possible blockcell length
  for (int BlockCellLen = MinBlockCellLen; BlockCellLen < MaxBlockCellLen + 1; ++BlockCellLen) {
    // 8. get stdDev
    T newStdDev = IterateAndOptimizeImp(ProcNum, BlockCellLen);
    // 9. update, for now we force the number of blocks to be exactly ProcNum
    if (newStdDev < stdDev && getAllBasicBlocks().size() == static_cast<std::size_t>(ProcNum)) {
      stdDev = newStdDev;
      bestBlockCellLen = BlockCellLen;
    }
    // print info
    if (stepinfo) {
      MPI_RANK(0)
      std::cout << "  " << std::setw(12) << BlockCellLen << " | " << newStdDev << std::endl;
    }
  }
  // perform the best optimization scheme
  IterateAndOptimizeImp(ProcNum, bestBlockCellLen);
  // print info
  MPI_RANK(0)
  std::size_t MaxBlockCellNum{};
  std::size_t MinBlockCellNum = std::numeric_limits<std::size_t>::max();
  std::size_t TotalCellNum{};
  for (const BasicBlock<T, 3> &block : getAllBasicBlocks()) {
    MaxBlockCellNum = std::max(MaxBlockCellNum, block.getN());
    MinBlockCellNum = std::min(MinBlockCellNum, block.getN());
    TotalCellNum += block.getN();
  }
  std::size_t AverageCellNum = static_cast<std::size_t>(TotalCellNum / getAllBasicBlocks().size());

  std::size_t OverlappedCellNum = ComputeOverlappedCellNum(getAllBasicBlocks());
  std::cout << "Final Optimization Result:\n"
            << "  using BlockCellLen:  " << bestBlockCellLen << " \n"
            << "  Total CellNum:       " << TotalCellNum << " \n"
            << "  Overlapped CellNum:  " << OverlappedCellNum << " \n"
            << "  Average CellNum:     " << AverageCellNum << " \n"
            << "  Max Block's CellNum: " << MaxBlockCellNum << " \n"
            << "  Min Block's CellNum: " << MinBlockCellNum << " \n"
            << "  StdDev:              " << stdDev << std::endl;
}

template <typename T>
std::size_t CountActiveCells(const BasicBlock<T, 3>& block,
                             const GeometryFlagField<T>& flagF,
                             std::uint8_t voidflag) {
  std::size_t count{};
  for (std::size_t id = 0; id < block.getN(); ++id) {
    const Vector<int, 3> loc = block.getLoc(id);
    if (flagF[block.getVoxel(loc)] != voidflag) ++count;
  }
  return count;
}

template <typename T>
T ComputeBlockNStdDev(const std::vector<BasicBlock<T, 3>> &Blocks, const GeometryFlagField<T>& flagF) {
  std::vector<std::size_t> Nvecs;
  T mean{};
  for (const BasicBlock<T, 3> &block : Blocks) {
    const std::size_t N = CountActiveCells(block, flagF, flagF._VoidFlag);
    Nvecs.push_back(N);
    mean += static_cast<T>(N);
  }
  mean /= Blocks.size();
  T stdDev{};
  for (std::size_t N : Nvecs) {
    stdDev += std::pow((static_cast<T>(N) / mean - T(1)), 2);
  }
  stdDev = std::sqrt(stdDev / Blocks.size());
  return stdDev;
}

template <typename T>
void buildSAT(int dir, const BasicBlock<T, 3>& block,
  const GeometryFlagField<T>& flagF, std::vector<std::size_t> &SAT) {
  SAT.clear();
  const int Nx = block.getNx();
  const int Ny = block.getNy();
  const int Nz = block.getNz();
  const std::uint8_t voidflag = flagF._VoidFlag;
  if (dir == 0) {
    SAT.reserve(Nx);
    for (int x = 0; x < Nx; ++x) {
      std::size_t sum{};
      for (int z = 0; z < Nz; ++z) {
        for (int y = 0; y < Ny; ++y) {
          const Vector<T, 3> vox = block.getVoxel(Vector<int, 3>{x, y, z});
          if (flagF[vox] != voidflag) ++sum; 
        }
      }
      SAT.push_back(sum);
    }
  } else if (dir == 1) {
    SAT.reserve(Ny);
    for (int y = 0; y < Ny; ++y) {
      std::size_t sum{};
      for (int z = 0; z < Nz; ++z) {
        for (int x = 0; x < Nx; ++x) {
          const Vector<T, 3> vox = block.getVoxel(Vector<int, 3>{x, y, z});
          if (flagF[vox] != voidflag) ++sum; 
        }
      }
      SAT.push_back(sum);
    }
  } else if (dir == 2) {
    SAT.reserve(Nz);
    for (int z = 0; z < Nz; ++z) {
      std::size_t sum{};
      for (int y = 0; y < Ny; ++y) {
        for (int x = 0; x < Nx; ++x) {
          const Vector<T, 3> vox = block.getVoxel(Vector<int, 3>{x, y, z});
          if (flagF[vox] != voidflag) ++sum; 
        }
      }
      SAT.push_back(sum);
    }
  }
}

template <typename T>
void cobisectImpl(BasicBlock<T, 3>& originBlock, std::vector<BasicBlock<T, 3>>& divideBlocks, 
  const GeometryFlagField<T>& flagF) {
  // 1. find the longest edge: 0 -> x, 1 -> y, 2 -> z
  int longestEdge = 2;
  NbrDirection dir = NbrDirection::ZN;
  int maxEdgeLen = originBlock.getNz();
  if (originBlock.getNy() > maxEdgeLen) {
    longestEdge = 1;
    dir = NbrDirection::YN;
    maxEdgeLen = originBlock.getNy();
  }
  if (originBlock.getNx() > maxEdgeLen) {
    longestEdge = 0;
    dir = NbrDirection::XN;
    maxEdgeLen = originBlock.getNx();
  }
  // 2. build the SAT of the longest edge from originBlock
  std::vector<std::size_t> SAT;
  buildSAT(longestEdge, originBlock, flagF, SAT);
  // 3. divide the block along the longest edge into 2 parts
  //    get the total number of cells and half total number of cells
  std::size_t total{};
  for (std::size_t i : SAT) total += i;
  std::size_t halftotal = total / 2;
  //   find the index where the sum of SAT is larger than halftotal
  std::size_t sum{};
  int idx{};
  for (std::size_t i = 0; i < SAT.size(); ++i) {
    sum += SAT[i];
    ++idx;
    if (sum > halftotal) break;
  }
  //    find which one is closer to halftotal
  if (idx > 0) {
    if (sum - halftotal > halftotal - sum + SAT[idx - 1]) --idx;
  }
  //    perform division
  int restidx = maxEdgeLen - idx;
  BasicBlock<T, 3> divideBlock1 = originBlock;
  BasicBlock<T, 3> divideBlock2 = originBlock;
  divideBlock1.resize(-restidx, getOpposite(dir));
  divideBlock2.resize(-idx, dir);
  //    add divideBlocks
  divideBlocks.push_back(divideBlock1);
  divideBlocks.push_back(divideBlock2);
}

template <typename T>
void cobisectImpl(int Edge, BasicBlock<T, 3>& originBlock, std::vector<BasicBlock<T, 3>>& divideBlocks, 
  const GeometryFlagField<T>& flagF) {
  // 1. find which edge
  NbrDirection dir = NbrDirection::NONE;
  int maxEdgeLen = originBlock.getMesh()[Edge];
  if (Edge == 0) {
    dir = NbrDirection::XN;
  } else if (Edge == 1) {
    dir = NbrDirection::YN;
  } else if (Edge == 2) {
    dir = NbrDirection::ZN;
  } else {
    IF_MPI_RANK(0) {std::cerr << "[cobisectImpl]: Edge must be 0, 1 or 2" << std::endl;}
    exit(1);
  }
  // 2. build the SAT of the longest edge from originBlock
  std::vector<std::size_t> SAT;
  buildSAT(Edge, originBlock, flagF, SAT);
  // 3. divide the block along the longest edge into 2 parts
  //    get the total number of cells and half total number of cells
  std::size_t total{};
  for (std::size_t i : SAT) total += i;
  std::size_t halftotal = total / 2;
  //   find the index where the sum of SAT is larger than halftotal
  std::size_t sum{};
  int idx{};
  for (std::size_t i = 0; i < SAT.size(); ++i) {
    sum += SAT[i];
    ++idx;
    if (sum > halftotal) break;
  }
  //    find which one is closer to halftotal
  if (idx > 0) {
    if (sum - halftotal > halftotal - sum + SAT[idx - 1]) --idx;
  }
  //    perform division
  int restidx = maxEdgeLen - idx;
  BasicBlock<T, 3> divideBlock1 = originBlock;
  BasicBlock<T, 3> divideBlock2 = originBlock;
  divideBlock1.resize(-restidx, getOpposite(dir));
  divideBlock2.resize(-idx, dir);
  //    add divideBlocks
  divideBlocks.push_back(divideBlock1);
  divideBlocks.push_back(divideBlock2);
}

template <typename T>
void cobisect(std::vector<BasicBlock<T, 3>>& originBlocks, std::vector<BasicBlock<T, 3>>& divideBlocks, 
  const GeometryFlagField<T>& flagF) {
  for(BasicBlock<T, 3>& block : originBlocks) {
    cobisectImpl(block, divideBlocks, flagF);
  }
}

template <typename T>
void cobisect(int Edge, std::vector<BasicBlock<T, 3>>& originBlocks, std::vector<BasicBlock<T, 3>>& divideBlocks, 
  const GeometryFlagField<T>& flagF) {
  for(BasicBlock<T, 3>& block : originBlocks) {
    cobisectImpl(Edge, block, divideBlocks, flagF);
  }
}

template <typename T>
void BlockGeometryHelper3D<T>::RCBOptimization(int ProcNum, bool verbose) {

  if (ProcNum == 1) {
    std::vector<BasicBlock<T, 3>> &BasicBlocks = getAllBasicBlocks();
    BasicBlocks.clear();
    BasicBlocks.push_back(_BaseBlock);
    BasicBlocks[0].setBlockId(0);
    RemoveUnusedCells(std::uint8_t{1}, true);
    // Derived from the previous block set; LoadBalancing() rebuilds it.
    _BlockIndexPtr0.clear();
    _BlockIndexPtr1.clear();
    return;
  }
  // 1. check if the ProcNum is power of 2 
  //    and decide number of iterations
  int ProcNumx = 1;
  int iter{};
  for (;ProcNumx < ProcNum;) {
    ++iter;
    ProcNumx *= 2;
  }
  if (ProcNumx != ProcNum) {
    IF_MPI_RANK(0) {
      std::cerr << "[BlockGeometryHelper3D<T>::RCBOptimization]: ProcNum must be power of 2" << std::endl;
    }
    exit(1);
  }
  
  std::vector<BasicBlock<T, 3>> originBlocks;
  originBlocks.push_back(_BaseBlock);
  std::vector<BasicBlock<T, 3>> divideBlocks;
  // 2. recursively divide blocks
  for (int i = 0; i < iter; ++i) {
    divideBlocks.clear();
    cobisect(originBlocks, divideBlocks, _FlagField);
    //  update originBlocks and divideBlocks
    originBlocks.clear();
    originBlocks = divideBlocks;
  }
  // 3. add divideBlocks to Blocks
  std::vector<BasicBlock<T, 3>> &BasicBlocks = getAllBasicBlocks();
  BasicBlocks.clear();
  BasicBlocks = divideBlocks;
  // Derived from the previous block set; LoadBalancing() rebuilds it.
  _BlockIndexPtr0.clear();
  _BlockIndexPtr1.clear();

  // 4. update block id
  for (std::size_t i = 0; i < BasicBlocks.size(); ++i) {
    BasicBlocks[i].setBlockId(i);
  }
  // 5. remove unused cells
  RemoveUnusedCells(std::uint8_t{1}, true);

  // 6. output info
  T stddev = ComputeBlockNStdDev(BasicBlocks, _FlagField);
  IF_MPI_RANK(0) {
    std::cout << "[BlockGeometryHelper3D<T>::RCBOptimization]:\n"
              << "  BlockNum: " << BasicBlocks.size() << "  with StdDev: " << stddev << std::endl;
  }
}

template <typename T>
void BlockGeometryHelper3D<T>::TRCBOptimization(int ProcNum, bool verbose) {
  // 0. check if the ProcNum is power of 2 
  //    and decide number of iterations
  int ProcNumx = 1;
  int iter{};
  for (;ProcNumx < ProcNum;) {
    ++iter;
    ProcNumx *= 2;
  }
  if (ProcNumx != ProcNum) {
    IF_MPI_RANK(0) {
      std::cerr << "[BlockGeometryHelper3D<T>::RCBOptimization]: ProcNum must be power of 2" << std::endl;
    }
    exit(1);
  }
  int titer = iter / 3;
  int riter = iter - titer * 3;
  
  std::vector<BasicBlock<T, 3>> originBlocks;
  originBlocks.push_back(_BaseBlock);
  std::vector<BasicBlock<T, 3>> divideBlocks;
  //    recursively divide blocks
  for (int i = 0; i < titer; ++i) {
    for (int j = 2; j >= 0; --j) {
      divideBlocks.clear();
      cobisect(j, originBlocks, divideBlocks, _FlagField);
      //  update originBlocks and divideBlocks
      originBlocks.clear();
      originBlocks = divideBlocks;
    }
  }
  for (int i = 0; i < riter; ++i) {
    divideBlocks.clear();
    cobisect(originBlocks, divideBlocks, _FlagField);
    //  update originBlocks and divideBlocks
    originBlocks.clear();
    originBlocks = divideBlocks;
  }
  // 4. add divideBlocks to Blocks
  std::vector<BasicBlock<T, 3>> &BasicBlocks = getAllBasicBlocks();
  BasicBlocks.clear();
  BasicBlocks = divideBlocks;
  // Derived from the previous block set; LoadBalancing() rebuilds it.
  _BlockIndexPtr0.clear();
  _BlockIndexPtr1.clear();

  // 5. remove unused cells
  RemoveUnusedCells(std::uint8_t{1}, false);
  //    update block id
  for (std::size_t i = 0; i < BasicBlocks.size(); ++i) {
    BasicBlocks[i].setBlockId(i);
  }
  // 6. output info
  T stddev = ComputeBlockNStdDev(BasicBlocks, _FlagField);
  IF_MPI_RANK(0) {
    std::cout << "[BlockGeometryHelper3D<T>::RCBOptimization]:\n"
              << "  BlockNum: " << BasicBlocks.size() << "  with StdDev: " << stddev << std::endl;
  }
}


template <typename T>
void BlockGeometryHelper3D<T>::LoadOptimization(int maxiter, T tolstddev, bool outputinfo) {
  std::vector<BasicBlock<T, 3>> &originBlocks = getAllBasicBlocks();
  InvalidateBlockIndexPtrs();
  if (originBlocks.size() == 1) return;
  // copy Blocks to a buffer vector
  std::vector<BasicBlock<T, 3>> Blocks = originBlocks;

  // old info
  // total number of cells
  std::size_t OldTotalCellNum{};
  for (const BasicBlock<T, 3> &block : Blocks) {
    OldTotalCellNum += block.getN();
  }
  // std dev
  T OldStdDev = ComputeBlockNStdDev(Blocks);
  // overlapped cell number
  std::size_t OldOverlappedCellNum = ComputeOverlappedCellNum(Blocks);  
  // end old info

  // update block id, make sure block id is consistent with the index in Blocks
  for (std::size_t i = 0; i < Blocks.size(); ++i) {
    Blocks[i].setBlockId(i);
  }
  // get nbr info for each BasicBlocks, each block has a vector of FaceNbrInfo
  std::vector<std::vector<FaceNbrInfo>> NbrInfos;
  
  buildFaceNbrInfos(Blocks, NbrInfos);

  // best number of cells per block
  const std::size_t BestN = OldTotalCellNum / Blocks.size();

  // get extension of the whole domain
  Vector<T, 3> min = Blocks[0].getMin();
  Vector<T, 3> max = Blocks[0].getMax();
  for (const BasicBlock<T, 3> &block : Blocks) {
    for (int i = 0; i < 3; ++i) {
      min[i] = std::min(min[i], block.getMin()[i]);
      max[i] = std::max(max[i], block.getMax()[i]);
    }
  }
  Vector<T, 3> ext = max - min;

  // get number of cells in each direction
  const T voxsize = Blocks[0].getVoxelSize();
  int TotalNx = static_cast<int>(std::round(ext[0] / voxsize));
  int TotalNy = static_cast<int>(std::round(ext[1] / voxsize));
  int TotalNz = static_cast<int>(std::round(ext[2] / voxsize));

  // let TotalNx: TotalNy: TotalNz = 1: a: b
  T a = static_cast<T>(TotalNy) / static_cast<T>(TotalNx);
  T b = static_cast<T>(TotalNz) / static_cast<T>(TotalNx);
  // BestNx: BestNy: BestNz = 1: a: b
  // BestNx*BestNy*BestNz = BestN
  // a*b*BestNx^3 = BestN
  int BestNx = static_cast<int>(std::round(std::pow(BestN / (a * b), 1.0 / 3.0)));
  int BestNy = static_cast<int>(std::round(a * BestNx));
  int BestNz = static_cast<int>(std::round(b * BestNx));
  int BestNxNy = BestNx * BestNy;
  int BestNxNz = BestNx * BestNz;
  int BestNyNz = BestNy * BestNz;
  // BestNx*BestNy*BestNz may not be exactly equal to BestN
  // adjust to make them as close as possible
  int diff = BestNx * BestNy * BestNz - BestN;
  while (diff != 0) {
    if (diff > 0) {
      if (diff >= BestNxNy) {
        BestNz -= 1;
      } else if (diff >= BestNxNz) {
        BestNy -= 1;
      } else if (diff >= BestNyNz) {
        BestNx -= 1;
      } else {
        // BestNx*BestNy*BestNz is already close to BestN
        // find if they could be closer
        int minface = std::min(std::min(BestNxNy, BestNxNz), BestNyNz);
        int newdiff = diff - minface;
        if (std::abs(newdiff) < diff) {
          // use newdiff
          if (BestNxNy <= BestNxNz && BestNxNy <= BestNyNz) {
            BestNz -= 1;
          } else if (BestNxNz <= BestNxNy && BestNxNz <= BestNyNz) {
            BestNy -= 1;
          } else {
            BestNx -= 1;
          }
        } else {
          // this is already the best
          break;
        }
      }
    } else if (diff < 0) {
      int _diff = std::abs(diff);
      if (_diff >= BestNxNy) {
        BestNz += 1;
      } else if (_diff >= BestNxNz) {
        BestNy += 1;
      } else if (_diff >= BestNyNz) {
        BestNx += 1;
      } else {
        // BestNx*BestNy*BestNz is already close to BestN
        // find if they could be closer
        int minface = std::min(std::min(BestNxNy, BestNxNz), BestNyNz);
        int newdiff = diff + minface;
        if (newdiff < _diff) {
          // use newdiff
          if (BestNxNy <= BestNxNz && BestNxNy <= BestNyNz) {
            BestNz += 1;
          } else if (BestNxNz <= BestNxNy && BestNxNz <= BestNyNz) {
            BestNy += 1;
          } else {
            BestNx += 1;
          }
        } else {
          // this is already the best
          break;
        }
      }
    }
    diff = BestNx * BestNy * BestNz - BestN;
  }

  // perform optimization
  int iter{};
  T min_stddev = OldStdDev;
  // only one layer of overlapped cells are considered
  std::size_t overlappedCellNum = OldOverlappedCellNum;

  // we have 2 optimization guidelines:
  // 1. size first: shrink or expand blocks to their cell number be as close as possible to BestN
  //    which is good for load balancing
  // 2. scale first: shrink or expand blocks to make their Nx, Ny, Nz be as close as possible to BestNx, BestNy, BestNz
  //    which is good for efficient communication(least number of overlapped cells)
  // we will try both guidelines and find the shceme with the minimum stddev 

  // we used overlappedCellNum here, and in the future we may design an algorithm to 
  // include both stddev and overlappedCellNum to choose the best scheme

  // 1. size first optimization
  while (iter < maxiter && min_stddev > tolstddev) {

    for (BasicBlock<T, 3> &block : Blocks) {
      // get block id
      std::size_t id = block.getBlockId();
      std::size_t N = block.getN();
      // get block's neighbors
      std::vector<FaceNbrInfo> &NbrInfo = NbrInfos[id];
      if (NbrInfo.empty()) continue;
      // get all neighbor types and determine movable faces/ resizable directions
      // movable faces: XN, XP| YN, YP| ZN, ZP
      // resizable directions: X| Y| Z
      // get all neighbor directions

      BasicBlock<T, 3> *nblockptr = nullptr;
      // shrink or expand
      if (N > BestN) {
        // find neighbors with the minimum number of cells
        std::size_t min_nblockN = Blocks[NbrInfo[0].NbrBlockId].getN();
        FaceNbrInfo* minN_info = &NbrInfo[0];
        for (FaceNbrInfo &info : NbrInfo) {
          if (!info.Movable) continue;
          if (Blocks[info.NbrBlockId].getN() < min_nblockN) {
            min_nblockN = Blocks[info.NbrBlockId].getN();
            minN_info = &info;
          }
        }
        if (!minN_info->Movable) continue;
        nblockptr = &Blocks[minN_info->NbrBlockId];
        // base and neighbors are already large enough
        // if (min_nblockN >= BestN) continue;
        // shrink base and expand neighbors
        // AdjustAdjacentBlockSize(block, *nblockptr, BestN, minN_info->Direction);
        // AdjustAdjacentBlockSize(block, *nblockptr, minN_info->Direction);
        AdjustAdjacentBlockSize_byStep(block, *nblockptr, BestN, minN_info->Direction);
      } else if (N < BestN) {
        // find neighbors with the maximum number of cells
        std::size_t max_nblockN = Blocks[NbrInfo[0].NbrBlockId].getN();
        FaceNbrInfo* maxN_info = &NbrInfo[0];
        for (FaceNbrInfo &info : NbrInfo) {
          if (!info.Movable) continue;
          if (Blocks[info.NbrBlockId].getN() > max_nblockN) {
            max_nblockN = Blocks[info.NbrBlockId].getN();
            maxN_info = &info;
          }
        }
        if (!maxN_info->Movable) continue;
        nblockptr = &Blocks[maxN_info->NbrBlockId];
        // base and neighbors are already small enough
        // if (max_nblockN <= BestN) continue;
        // expand base and shrink neighbors
        // AdjustAdjacentBlockSize(block, *nblockptr, BestN, maxN_info->Direction);
        // AdjustAdjacentBlockSize(block, *nblockptr, maxN_info->Direction);
        AdjustAdjacentBlockSize_byStep(block, *nblockptr, BestN, maxN_info->Direction);
      } else if (N == BestN) {
        // do nothing
        continue;
      }
      // end shrink or expand
      // nbr info may be changed, update it
      buildFaceNbrInfos(Blocks, NbrInfos);

    }

    ++iter;

    T stddev = ComputeBlockNStdDev(Blocks);
    if (stddev < min_stddev) {
      min_stddev = stddev;
      overlappedCellNum = ComputeOverlappedCellNum(Blocks);
      // copy Blocks to originBlocks
      originBlocks = Blocks;
    }
    
  }

  // 2. scale first optimization


  // print info
  if (!outputinfo) return;
  MPI_RANK(0)
  std::size_t TotalCellNum{};
  for (const BasicBlock<T, 3> &block : originBlocks) {
    TotalCellNum += block.getN();
  }
  std::cout << "[BlockGeometryHelper3D<T>::LoadOptimization]:\n"
            << "  After              " << iter << " iterations\n"
            << "  Total CellNum:     " << OldTotalCellNum << " -> " << TotalCellNum << "\n"
            << "  StdDev:            " << OldStdDev << " -> " << min_stddev << "\n"
            << "  OverlappedCellNum: " << OldOverlappedCellNum << " -> " << overlappedCellNum << std::endl;
}


// --- fill-aware decomposition helpers -------------------------------------

struct DecompActiveBox {
  Vector<int, 3> Lo{std::numeric_limits<int>::max(),
                    std::numeric_limits<int>::max(),
                    std::numeric_limits<int>::max()};
  Vector<int, 3> Hi{-1, -1, -1};
  std::size_t Count{0};

  bool empty() const { return Count == 0; }

  void add(const Vector<int, 3>& loc) {
    for (int a = 0; a < 3; ++a) {
      Lo[a] = std::min(Lo[a], loc[a]);
      Hi[a] = std::max(Hi[a], loc[a]);
    }
    ++Count;
  }

  void merge(const DecompActiveBox& other) {
    if (other.empty()) return;
    for (int a = 0; a < 3; ++a) {
      Lo[a] = std::min(Lo[a], other.Lo[a]);
      Hi[a] = std::max(Hi[a], other.Hi[a]);
    }
    Count += other.Count;
  }
};

struct DecompSplitChoice {
  bool Valid{false};
  int Axis{-1};
  int Cut{-1};
  std::size_t Score{std::numeric_limits<std::size_t>::max()};
  // Tie-break when the trimmed footprint is equal: prefer isolating a larger
  // fully active half, then a more balanced cut.
  std::size_t FullVolume{0};
  std::size_t MaxHalfVolume{std::numeric_limits<std::size_t>::max()};
};

// Dense cells a half would allocate after trimming to its active bounding box:
// `ext` void layers stay on each side like RemoveUnusedCells(), and each block
// carries `overlap` halo layers on every face.
inline std::size_t DecompTrimmedCells(const DecompActiveBox& box, int axis,
                                      int cut, bool lowSide, int ext, int overlap,
                                      const Vector<int, 3>& mesh) {
  std::size_t cells = 1;
  for (int a = 0; a < 3; ++a) {
    int lo = std::max(0, box.Lo[a] - ext);
    int hi = std::min(mesh[a] - 1, box.Hi[a] + ext);
    if (a == axis) {
      if (lowSide) hi = std::min(hi, cut - 1);
      else lo = std::max(lo, cut);
    }
    cells *= static_cast<std::size_t>(hi - lo + 1 + 2 * overlap);
  }
  return cells;
}

// Best cut along any axis: the one whose two trimmed halves allocate the
// fewest cells.  A cut through a solid or void slab removes that slab from
// both bounding boxes, which is the footprint gain a uniform split cannot see.
template <typename T>
DecompSplitChoice FindDecompSplit(const BasicBlock<T, 3>& block,
                                  const GeometryFlagField<T>& flagF,
                                  std::uint8_t voidflag, int ext, int overlap) {
  DecompSplitChoice best;
  std::vector<Vector<int, 3>> active;
  active.reserve(block.getN());
  for (std::size_t id = 0; id < block.getN(); ++id) {
    const Vector<int, 3> loc = block.getLoc(id);
    if (flagF[block.getVoxel(loc)] != voidflag) active.push_back(loc);
  }
  if (active.size() < 2) return best;

  const Vector<int, 3> mesh = block.getMesh();
  for (int axis = 0; axis < 3; ++axis) {
    const int m = mesh[axis];
    if (m < 2) continue;
    std::vector<DecompActiveBox> bucket(static_cast<std::size_t>(m));
    for (const Vector<int, 3>& loc : active) {
      bucket[static_cast<std::size_t>(loc[axis])].add(loc);
    }
    std::vector<DecompActiveBox> pre(static_cast<std::size_t>(m) + 1);
    std::vector<DecompActiveBox> suf(static_cast<std::size_t>(m) + 1);
    for (int c = 1; c <= m; ++c) {
      pre[c] = pre[c - 1];
      pre[c].merge(bucket[static_cast<std::size_t>(c - 1)]);
    }
    for (int c = m - 1; c >= 0; --c) {
      suf[c] = suf[c + 1];
      suf[c].merge(bucket[static_cast<std::size_t>(c)]);
    }
    for (int c = 1; c < m; ++c) {
      if (pre[c].empty() || suf[c].empty()) continue;
      const std::size_t score =
        DecompTrimmedCells(pre[c], axis, c, true, ext, overlap, mesh) +
        DecompTrimmedCells(suf[c], axis, c, false, ext, overlap, mesh);
      const int b = (axis + 1) % 3;
      const int d = (axis + 2) % 3;
      const std::size_t lowVolume =
        static_cast<std::size_t>(c) * static_cast<std::size_t>(mesh[b]) *
        static_cast<std::size_t>(mesh[d]);
      const std::size_t highVolume =
        static_cast<std::size_t>(m - c) * static_cast<std::size_t>(mesh[b]) *
        static_cast<std::size_t>(mesh[d]);
      const std::size_t fullVolume = std::max(
        pre[c].Count == lowVolume ? lowVolume : std::size_t{0},
        suf[c].Count == highVolume ? highVolume : std::size_t{0});
      const std::size_t maxHalfVolume = std::max(lowVolume, highVolume);

      bool better = false;
      if (score < best.Score) {
        better = true;
      } else if (score == best.Score) {
        if (fullVolume != best.FullVolume) {
          better = fullVolume > best.FullVolume;
        } else if (maxHalfVolume != best.MaxHalfVolume) {
          better = maxHalfVolume < best.MaxHalfVolume;
        }
      }
      if (better) {
        best.Valid = true;
        best.Axis = axis;
        best.Cut = c;
        best.Score = score;
        best.FullVolume = fullVolume;
        best.MaxHalfVolume = maxHalfVolume;
      }
    }
  }
  return best;
}

template <typename T>
std::size_t ShrinkBlockToActive(BasicBlock<T, 3>& block,
                                const GeometryFlagField<T>& flagF,
                                std::uint8_t voidflag, int ext) {
  const Vector<int, 3> mesh = block.getMesh();
  Vector<int, 3> lo{mesh[0], mesh[1], mesh[2]};
  Vector<int, 3> hi{-1, -1, -1};
  for (std::size_t id = 0; id < block.getN(); ++id) {
    const Vector<int, 3> loc = block.getLoc(id);
    if (flagF[block.getVoxel(loc)] == voidflag) continue;
    for (int a = 0; a < 3; ++a) {
      lo[a] = std::min(lo[a], loc[a]);
      hi[a] = std::max(hi[a], loc[a]);
    }
  }
  if (hi[0] < 0) return 0;
  for (int a = 0; a < 3; ++a) {
    lo[a] = std::max(0, lo[a] - ext);
    hi[a] = std::min(mesh[a] - 1, hi[a] + ext);
  }
  for (int a = 0; a < 3; ++a) {
    const NbrDirection neg =
      a == 0 ? NbrDirection::XN : (a == 1 ? NbrDirection::YN : NbrDirection::ZN);
    const NbrDirection pos =
      a == 0 ? NbrDirection::XP : (a == 1 ? NbrDirection::YP : NbrDirection::ZP);
    if (lo[a] > 0) block.resize(-lo[a], neg);
    const int removePos = mesh[a] - 1 - hi[a];
    if (removePos > 0) block.resize(-removePos, pos);
  }
  return block.getN();
}

// Dense footprint of a block: base box plus the overlap halo on every face.
template <typename T>
std::size_t DecompAllocated(const BasicBlock<T, 3>& block, int overlap) {
  return static_cast<std::size_t>(block.getNx() + 2 * overlap) *
         static_cast<std::size_t>(block.getNy() + 2 * overlap) *
         static_cast<std::size_t>(block.getNz() + 2 * overlap);
}

template <typename T>
bool SplitBlock(const BasicBlock<T, 3>& block, int axis, int cut,
                const GeometryFlagField<T>& flagF, std::uint8_t voidflag,
                int ext, BasicBlock<T, 3>& low, BasicBlock<T, 3>& high) {
  const Vector<int, 3> mesh = block.getMesh();
  if (axis < 0 || axis > 2 || cut <= 0 || cut >= mesh[axis]) return false;
  const NbrDirection pos =
    axis == 0 ? NbrDirection::XP : (axis == 1 ? NbrDirection::YP : NbrDirection::ZP);
  const NbrDirection neg =
    axis == 0 ? NbrDirection::XN : (axis == 1 ? NbrDirection::YN : NbrDirection::ZN);
  low = block;
  high = block;
  low.resize(-(mesh[axis] - cut), pos);
  high.resize(-cut, neg);
  if (ShrinkBlockToActive(low, flagF, voidflag, ext) == 0) return false;
  if (ShrinkBlockToActive(high, flagF, voidflag, ext) == 0) return false;
  return true;
}

// Best dense footprint reachable by repeatedly taking the best cut of a
// block.  The first cut of a slab run usually costs halo before the later
// cuts remove the void, so the immediate score cannot decide acceptance.
template <typename T>
std::size_t DecompPotential(const BasicBlock<T, 3>& block,
                            const GeometryFlagField<T>& flagF,
                            std::uint8_t voidflag, int ext, int overlap,
                            int depth) {
  const std::size_t current = DecompAllocated(block, overlap);
  if (depth <= 0) return current;
  const std::size_t active = CountActiveCells(block, flagF, voidflag);
  if (active < 2 || active == block.getN()) return current;
  const DecompSplitChoice choice =
    FindDecompSplit(block, flagF, voidflag, ext, overlap);
  if (!choice.Valid) return current;
  BasicBlock<T, 3> low;
  BasicBlock<T, 3> high;
  if (!SplitBlock(block, choice.Axis, choice.Cut, flagF, voidflag, ext, low,
                  high)) {
    return current;
  }
  const std::size_t potential =
    DecompPotential(low, flagF, voidflag, ext, overlap, depth - 1) +
    DecompPotential(high, flagF, voidflag, ext, overlap, depth - 1);
  return std::min(current, potential);
}

template <typename T>
void BlockGeometryHelper3D<T>::FillAwareDecomposition(int MaxBlocks,
                                                      T TargetOwnedFill,
                                                      bool verbose) {
  std::vector<BasicBlock<T, 3>>& blocks = getAllBasicBlocks();
  if (blocks.empty()) {
    blocks.push_back(_BaseBlock);
    blocks.front().setBlockId(0);
  }
  const std::uint8_t voidflag = _FlagField._VoidFlag;
  RemoveUnusedCells(voidflag, false);
  auto dropEmpty = [&]() {
    blocks.erase(std::remove_if(blocks.begin(), blocks.end(),
                                [&](const BasicBlock<T, 3>& block) {
                                  return CountActiveCells(block, _FlagField,
                                                          voidflag) == 0;
                                }),
                 blocks.end());
  };
  dropEmpty();
  if (blocks.empty()) {
    std::cerr << "[FillAwareDecomposition]: no active cells to decompose"
              << std::endl;
    exit(1);
  }

  std::size_t totalActive = 0;
  for (const BasicBlock<T, 3>& block : blocks) {
    totalActive += CountActiveCells(block, _FlagField, voidflag);
  }

  // The first cut of a slab run usually costs halo before the later cuts
  // remove the void, so a block is accepted only when its whole split subtree
  // reduces the dense footprint.  A fully active block has nothing to gain.
  constexpr int SplitLookahead = 4;
  while (MaxBlocks <= 0 || static_cast<int>(blocks.size()) < MaxBlocks) {
    std::size_t allocated = 0;
    for (const BasicBlock<T, 3>& block : blocks) {
      allocated += DecompAllocated(block, _Overlap);
    }
    if (TargetOwnedFill > T(0) &&
        static_cast<T>(totalActive) / static_cast<T>(allocated) >=
          TargetOwnedFill) {
      break;
    }

    int bestBlock = -1;
    DecompSplitChoice best;
    double bestFill = 2.;
    std::size_t bestGain = 0;
    for (std::size_t ib = 0; ib < blocks.size(); ++ib) {
      const std::size_t active =
        CountActiveCells(blocks[ib], _FlagField, voidflag);
      if (active < 2 || active == blocks[ib].getN()) continue;
      const std::size_t current = DecompAllocated(blocks[ib], _Overlap);
      const std::size_t potential =
        DecompPotential(blocks[ib], _FlagField, voidflag, _Ext, _Overlap,
                        SplitLookahead);
      if (potential >= current) continue;
      const DecompSplitChoice choice =
        FindDecompSplit(blocks[ib], _FlagField, voidflag, _Ext, _Overlap);
      if (!choice.Valid) continue;
      const double fill = static_cast<double>(active) / static_cast<double>(current);
      const std::size_t gain = current - potential;
      if (bestBlock < 0 || fill < bestFill ||
          (fill == bestFill && gain > bestGain)) {
        bestBlock = static_cast<int>(ib);
        best = choice;
        bestFill = fill;
        bestGain = gain;
      }
    }
    if (bestBlock < 0) break;

    BasicBlock<T, 3> low;
    BasicBlock<T, 3> high;
    if (!SplitBlock(blocks[static_cast<std::size_t>(bestBlock)], best.Axis,
                    best.Cut, _FlagField, voidflag, _Ext, low, high)) {
      break;
    }
    blocks.erase(blocks.begin() + bestBlock);
    blocks.push_back(low);
    blocks.push_back(high);
    dropEmpty();
  }

  // The split order depends on the search; sort by global index before
  // assigning ids so the table is reproducible from the geometry alone.
  std::sort(blocks.begin(), blocks.end(),
            [](const BasicBlock<T, 3>& a, const BasicBlock<T, 3>& b) {
              const Vector<int, 3>& ai = a.getIdxBlock().getMin();
              const Vector<int, 3>& bi = b.getIdxBlock().getMin();
              for (int d = 0; d < 3; ++d) {
                if (ai[d] != bi[d]) return ai[d] < bi[d];
              }
              for (int d = 0; d < 3; ++d) {
                if (a.getMesh()[d] != b.getMesh()[d]) {
                  return a.getMesh()[d] < b.getMesh()[d];
                }
              }
              return false;
            });
  for (std::size_t i = 0; i < blocks.size(); ++i) {
    blocks[i].setBlockId(static_cast<int>(i));
  }
  InvalidateBlockIndexPtrs();
  ValidateActiveCoverage(voidflag, false);

  if (verbose) {
    std::size_t allocated = 0;
    for (const BasicBlock<T, 3>& block : blocks) {
      allocated += DecompAllocated(block, _Overlap);
    }
    const double fill =
      allocated ? static_cast<double>(totalActive) / static_cast<double>(allocated) : 0.;
    MPI_RANK(0)
    std::cout << "[FillAwareDecomposition]:\n"
              << "  Blocks:       " << blocks.size() << "\n"
              << "  Owned active: " << totalActive << "\n"
              << "  Allocated:    " << allocated << "\n"
              << "  Owned fill:   " << fill << std::endl;
  }
}

template <typename T>
std::vector<BlockLayoutEntry> BlockGeometryHelper3D<T>::GetBlockLayout() const {
  const std::vector<BasicBlock<T, 3>>& blocks = getAllBasicBlocks();
  std::vector<BlockLayoutEntry> layout;
  layout.reserve(blocks.size());
  for (const BasicBlock<T, 3>& block : blocks) {
    BlockLayoutEntry entry;
    entry.BlockId = block.getBlockId();
    entry.IndexMin = block.getIdxBlock().getMin();
    entry.Mesh = block.getMesh();
    entry.Overlap = _Overlap;
    entry.Level = block.getLevel();
    layout.push_back(entry);
  }
  std::sort(layout.begin(), layout.end(),
            [](const BlockLayoutEntry& a, const BlockLayoutEntry& b) {
              if (a.BlockId != b.BlockId) return a.BlockId < b.BlockId;
              for (int d = 0; d < 3; ++d) {
                if (a.IndexMin[d] != b.IndexMin[d]) {
                  return a.IndexMin[d] < b.IndexMin[d];
                }
              }
              for (int d = 0; d < 3; ++d) {
                if (a.Mesh[d] != b.Mesh[d]) return a.Mesh[d] < b.Mesh[d];
              }
              return false;
            });
  return layout;
}

template <typename T>
void BlockGeometryHelper3D<T>::ValidateActiveCoverage(std::uint8_t voidflag,
                                                      bool verbose) const {
  const std::vector<BasicBlock<T, 3>>& blocks = getAllBasicBlocks();
  const Vector<int, 3> baseMin = _BaseBlock.getIdxBlock().getMin();
  const Vector<int, 3> baseMesh = _BaseBlock.getMesh();
  std::vector<std::uint8_t> count(_BaseBlock.getN(), std::uint8_t{0});

  std::size_t assigned = 0;
  for (const BasicBlock<T, 3>& block : blocks) {
    const Vector<int, 3> blockMin = block.getIdxBlock().getMin();
    for (std::size_t id = 0; id < block.getN(); ++id) {
      const Vector<int, 3> loc = block.getLoc(id);
      if (_FlagField[block.getVoxel(loc)] == voidflag) continue;
      const Vector<int, 3> g = blockMin - baseMin + loc;
      if (g[0] < 0 || g[0] >= baseMesh[0] || g[1] < 0 ||
          g[1] >= baseMesh[1] || g[2] < 0 || g[2] >= baseMesh[2]) {
        std::cerr << "[ValidateActiveCoverage]: block " << block.getBlockId()
                  << " owns an active cell outside the base block at ("
                  << g[0] << ", " << g[1] << ", " << g[2] << ")" << std::endl;
        exit(1);
      }
      ++count[_BaseBlock.getIndex(g)];
      ++assigned;
    }
  }

  std::size_t activeTotal = 0;
  for (std::size_t id = 0; id < _BaseBlock.getN(); ++id) {
    const Vector<int, 3> loc = _BaseBlock.getLoc(id);
    if (_FlagField[_BaseBlock.getVoxel(loc)] == voidflag) continue;
    ++activeTotal;
    if (count[id] != 1) {
      std::cerr << "[ValidateActiveCoverage]: active cell (" << loc[0] << ", "
                << loc[1] << ", " << loc[2] << ") is owned " << int(count[id])
                << " times" << std::endl;
      exit(1);
    }
  }
  if (assigned != activeTotal) {
    std::cerr << "[ValidateActiveCoverage]: assigned " << assigned
              << " active cells, base has " << activeTotal << std::endl;
    exit(1);
  }
  if (verbose) {
    MPI_RANK(0)
    std::cout << "[ValidateActiveCoverage]: " << blocks.size() << " blocks own "
              << activeTotal << " active cells exactly once" << std::endl;
  }
}

// --- partition planner integration ---

template <typename T>
std::vector<std::uint8_t> BlockGeometryHelper3D<T>::BuildActiveMask(
    std::uint8_t voidflag) {
  std::vector<std::uint8_t> active(static_cast<std::size_t>(_BaseBlock.getN()), 0);
  if (!_FlagField.isInitialized()) {
    std::fill(active.begin(), active.end(), std::uint8_t{1});
    return active;
  }
  const int nx = _BaseBlock.getNx();
  const int ny = _BaseBlock.getNy();
  const int nz = _BaseBlock.getNz();
  for (int z = 0; z < nz; ++z) {
    for (int y = 0; y < ny; ++y) {
      for (int x = 0; x < nx; ++x) {
        const Vector<int, 3> loc{x, y, z};
        const std::size_t id = _BaseBlock.getIndex(loc);
        active[id] =
            (_FlagField[_BaseBlock.getVoxel(loc)] != voidflag) ? 1 : 0;
      }
    }
  }
  return active;
}

template <typename T>
flbgeo::PartitionMetrics BlockGeometryHelper3D<T>::MeasurePartition(
    int overlap, bool verbose) {
  const std::uint8_t voidflag =
      _FlagField.isInitialized() ? _FlagField._VoidFlag : std::uint8_t{1};
  const std::vector<std::uint8_t> active = BuildActiveMask(voidflag);
  const int ov = overlap < 0 ? _Overlap : overlap;
  flbgeo::PartitionMetrics metrics = flbgeo::MeasurePartitionLayout(
      _BaseBlock, active, getAllBasicBlocks(), getAllBlockIndices(), ov);
  if (verbose) {
    IF_MPI_RANK(0) { flbgeo::PrintPartitionMetrics(metrics, "MeasurePartition"); }
  }
  return metrics;
}

template <typename T>
flbgeo::PartitionPlan<T, 3> BlockGeometryHelper3D<T>::PlanPartition(
    flbgeo::PartitionParams params) {
  if (params.Ranks < 1) params.Ranks = mpi().getSize();
  if (params.Threads < 1) params.Threads = 1;
  if (params.Overlap < 0) params.Overlap = _Overlap;
  const bool verbose = params.Verbose;
  params.Verbose = false;
  const std::uint8_t voidflag =
      _FlagField.isInitialized() ? _FlagField._VoidFlag : std::uint8_t{1};
  const std::vector<std::uint8_t> active = BuildActiveMask(voidflag);
  flbgeo::PartitionPlan<T, 3> plan =
      flbgeo::PlanPartition<T, 3>(_BaseBlock, active, params);
  if (verbose) {
    IF_MPI_RANK(0) {
      flbgeo::PrintPartitionMetrics(plan.Metrics, "PartitionPlanner");
    }
  }
  return plan;
}

template <typename T>
void BlockGeometryHelper3D<T>::ApplyPartitionPlan(
    const flbgeo::PartitionPlan<T, 3>& plan) {
  std::string error;
  if (!flbgeo::ValidatePartitionPlanAssignment(plan, mpi().getSize(), &error)) {
    std::cerr << "[ApplyPartitionPlan]: invalid partition plan: " << error
              << std::endl;
    exit(1);
  }

  // Normalize RankBlocks to the 0..N-1 block ids assigned below so
  // getAllBasicBlock(blockid) stays valid even for caller-supplied block ids.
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

  std::vector<BasicBlock<T, 3>>& blocks = getAllBasicBlocks();
  blocks = plan.Blocks;
  for (std::size_t i = 0; i < blocks.size(); ++i) {
    blocks[i].setBlockId(static_cast<int>(i));
  }
  // Planner blocks are level 0; do not keep a stale refined level for
  // BlockGeometry construction.
  _MaxLevel = 0;
  // Swap the active index table the same way LoadBalancing() does so that
  // getAllBlockIndices()/getAllBlockIndexPtrs() expose the new assignment.
  std::vector<std::vector<int>>& oldIndices = getAllOldBlockIndices();
  oldIndices.clear();
  _IndexExchanged = !_IndexExchanged;
  std::vector<std::vector<int>>& indices = getAllBlockIndices();
  indices = normalized;
  InvalidateBlockIndexPtrs();
  std::vector<std::vector<BasicBlock<T, 3>*>>& ptrs = getAllBlockIndexPtrs();
  ptrs.resize(indices.size());
  for (std::size_t r = 0; r < indices.size(); ++r) {
    ptrs[r].clear();
    for (int id : indices[r]) {
      ptrs[r].push_back(&blocks[static_cast<std::size_t>(id)]);
    }
  }
#ifdef MPI_ENABLED
  // BlockGeometry3D builds its MPI links from _MPIBlockNbrs; skipping this
  // leaves a fresh table empty or a previously LoadBalanced table stale.
  SetupMPINbrs();
#endif
}

template <typename T>
flbgeo::PartitionMetrics BlockGeometryHelper3D<T>::RankFirstDecomposition(
    flbgeo::PartitionParams params, bool verbose) {
  const bool print = verbose || params.Verbose;
  params.Verbose = false;
  flbgeo::PartitionPlan<T, 3> plan = PlanPartition(params);
  ApplyPartitionPlan(plan);
  if (print) {
    IF_MPI_RANK(0) {
      flbgeo::PrintPartitionMetrics(plan.Metrics, "RankFirstDecomposition");
    }
  }
  return plan.Metrics;
}
