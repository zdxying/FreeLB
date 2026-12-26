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

// block_geometry2d_helper.hh
// BlockGeometryHelper2D construction, blocks, refine and load balancing (included by block_geometry2d.hh)

#pragma once

#include "geometry/block_geometry2d.h"
#include "geometry/block_link_meta.h"
#include "parallel/comm_plan.h"
#include "data_struct/field.h"
#include "geometry/intp_stencil.h"
#include "geometry/aver_stencil.h"

// BlockGeometryHelper2D

template <typename T>
BlockGeometryHelper2D<T>::BlockGeometryHelper2D(int Nx, int Ny, const AABB<T, 2> &AABBs,
                                                T voxelSize, int blockcelllen,
                                                std::uint8_t llimit, int overlap)
    : BasicBlock<T, 2>(voxelSize, AABBs.getExtended(Vector<T, 2>{voxelSize * overlap}),
                       AABB<int, 2>(Vector<int, 2>{0}, Vector<int, 2>{Nx - 1 + 2*overlap, Ny - 1 + 2*overlap})),
      _BaseBlock(voxelSize, AABBs,
                 AABB<int, 2>(Vector<int, 2>{overlap}, Vector<int, 2>{Nx - 1 + overlap, Ny - 1 + overlap})),
      BlockCellLen(blockcelllen), _Overlap(overlap), _LevelLimit(llimit), _MaxLevel(std::uint8_t(0)), 
      _Exchanged(true), _IndexExchanged(true) {
  if (BlockCellLen < 4) {
    std::cerr << "BlockGeometryHelper2D<T>, BlockCellLen < 4" << std::endl;
  }
  CellsNx = _BaseBlock.getNx() / BlockCellLen;
  CellsNy = _BaseBlock.getNy() / BlockCellLen;
  CellsN = CellsNx * CellsNy;

  Delta_Cellidx = {-CellsNx - 1, -CellsNx, -CellsNx + 1, -1, 1,
                   CellsNx - 1,  CellsNx,  CellsNx + 1};

  CreateBlockCells();
}

template <typename T>
BlockGeometryHelper2D<T>::BlockGeometryHelper2D(const BlockReader<T,2>& blockreader, bool useReaderOlap) 
    : BasicBlock<T, 2>(blockreader.getBasicBlock()), _BaseBlock(blockreader.getBaseBlock()), 
      BlockCellLen(0), _Overlap(1), _LevelLimit(std::uint8_t{}), _MaxLevel(blockreader.getMaxLevel()),
      _Exchanged(true), _IndexExchanged(true) {
  // create new blocks on relatively older blocks
  std::vector<BasicBlock<T, 2>> &BasicBlocks = getAllOldBasicBlocks();
  BasicBlocks.clear();
  // now old blocks become new blocks
  _Exchanged = !_Exchanged;
  InvalidateBlockIndexPtrs();
  // create blocks from Block Reader
  int iblock{};
  for (const BasicBlock<T, 2> &baseblock : blockreader.getBlocks()) {
    int overlap{};
    if (useReaderOlap) {
      overlap = blockreader.getOverlaps()[iblock];
    } else {
      overlap = (baseblock.getLevel() != std::uint8_t(0)) ? 2 : 1;
    }
    BasicBlocks.emplace_back(baseblock, overlap);
    ++iblock;
  }
}

template <typename T>
void BlockGeometryHelper2D<T>::CreateBlockCells() {
  // buffer vector to store cell aabbs
  std::vector<AABB<int, 2>> AABBCells;
  AABBCells.reserve(CellsN);
  // divide base block into cell aabbs
  _BaseBlock.getIdxBlock().divide(CellsNx, CellsNy, AABBCells);
  // create cell blocks from cell aabbs
  _BlockCells.reserve(CellsN);
  int blockid = 0;
  T voxsize = BasicBlock<T, 2>::getVoxelSize();
  Vector<T, 2> _Min = BasicBlock<T, 2>::_min;
  for (const AABB<int, 2> &aabbcell : AABBCells) {
    Vector<T, 2> MIN = aabbcell.getMin() * voxsize + _Min;
    Vector<T, 2> MAX = (aabbcell.getMax() + Vector<T, 2>{T(1)}) * voxsize + _Min;
    AABB<T, 2> aabb(MIN, MAX);
    _BlockCells.emplace_back(voxsize, aabb, aabbcell, blockid);
    _BlockCellTags.emplace_back(BlockCellTag::none);
    ++blockid;
  }
}

template <typename T>
void BlockGeometryHelper2D<T>::UpdateMaxLevel() {
  _MaxLevel = std::uint8_t(0);
  for (const BasicBlock<T, 2> &block : _BlockCells) {
    if (block.getLevel() > _MaxLevel) _MaxLevel = block.getLevel();
  }
}

template <typename T>
void BlockGeometryHelper2D<T>::CreateBlocks() {
  // collect info
  std::vector<std::size_t> BlockCellNumVec;
  // create new blocks on relatively older blocks
  std::vector<BasicBlock<T, 2>> &BasicBlocks = getAllOldBasicBlocks();
  BasicBlocks.clear();
  // now old blocks become new blocks
  _Exchanged = !_Exchanged;
  InvalidateBlockIndexPtrs();
  // buffer array visited
  bool *visited = new bool[CellsN];
  std::fill(visited, visited + CellsN, false);
  // create blocks
  int blockid = 0;
  for (int j = 0; j < CellsNy; ++j) {
    for (int i = 0; i < CellsNx; ++i) {
      std::size_t id = i + j * CellsNx;
      if (visited[id]) {
        continue;
      }
      // get level
      std::uint8_t level = _BlockCells[id].getLevel();
      T voxsize = _BlockCells[id].getVoxelSize();
      Vector<int, 2> NewMesh = _BlockCells[id].getMesh();
      // expand block along x
      int Nx = 1;
      std::size_t tempid = id + Nx;
      while (i + Nx < CellsNx && _BlockCells[tempid].getLevel() == level &&
             !visited[tempid]) {
        NewMesh[0] += _BlockCells[tempid].getNx();
        ++Nx;
        ++tempid;
      }
      // expand block along y
      int Ny = 1;
      std::size_t startid = id + Ny * CellsNx;
      while (j + Ny < CellsNy) {
        startid = id + Ny * CellsNx;
        tempid = startid;
        for (int k = 0; k < Nx; ++k) {
          if (_BlockCells[tempid].getLevel() == level && !visited[tempid]) {
            ++tempid;
          } else {
            goto end_y_expansion;
          }
        }
        ++Ny;
        NewMesh[1] += _BlockCells[startid].getNy();
      }
      end_y_expansion:

      BlockCellNumVec.push_back(Nx * Ny);
      // create block
      Vector<int, 2> Ext = BlockCellLen * Vector<int, 2>{Nx, Ny};
      Vector<int, 2> min = _BlockCells[id].getIdxBlock().getMin();
      Vector<int, 2> max = min + Ext - Vector<int, 2>{1};
      AABB<int, 2> idxblock(min, max);
      Vector<T, 2> MIN = _BlockCells[id].getMin();
      int ratio = static_cast<int>(std::pow(2, static_cast<int>(level)));
      Vector<T, 2> MAX = Ext * voxsize * ratio + MIN;
      AABB<T, 2> block(MIN, MAX);
      BasicBlocks.emplace_back(level, voxsize, blockid, block, idxblock, NewMesh);
      blockid++;
      // set visited
      for (int jj = 0; jj < Ny; ++jj) {
        startid = id + jj * CellsNx;
        for (int ii = 0; ii < Nx; ++ii) {
          visited[startid + ii] = true;
        }
      }
    }
  }
  // delete buffer
  delete[] visited;
  // update max level
  UpdateMaxLevel();

  // print info
  // find min and max block cell num
  std::size_t min = BlockCellNumVec[0];
  std::size_t max = BlockCellNumVec[0];
  for (std::size_t x : BlockCellNumVec) {
    min = x < min ? x : min;
    max = x > max ? x : max;
  }
  T aver = T(CellsN) / BasicBlocks.size();

  MPI_RANK(0)
  std::cout << "[BlockGeometryHelper2D<T>::CreateBlocks]: " << BasicBlocks.size() << " Blocks created, with: \n"
            << "  Min BlockCell Num: " << min << ", Max BlockCell Num: " << max << ", Average Block Cell Num: " << aver
            << std::endl;
}

template <typename T>
void BlockGeometryHelper2D<T>::CreateBlocks(int blockXNum, int blockYNum) {
  // create new blocks on relatively older blocks
  std::vector<BasicBlock<T, 2>> &BasicBlocks = getAllOldBasicBlocks();
  BasicBlocks.clear();
  // now old blocks become new blocks
  _Exchanged = !_Exchanged;
  InvalidateBlockIndexPtrs();
  // divide blocks manually
  DivideBlock2D(_BaseBlock, blockXNum, blockYNum, BasicBlocks);
}

template <typename T>
template <typename Func>
void BlockGeometryHelper2D<T>::forEachBlockCell(const Func& func) {
  for (BasicBlock<T, 2> &block : _BlockCells) {
    func(block);
  }
}

template <typename T>
void BlockGeometryHelper2D<T>::LoadBalancing(int ProcessNum, bool rcb) {
  std::vector<std::vector<int>> &BlockIndex = getAllOldBlockIndices();
  BlockIndex.clear();
  std::vector<std::vector<BasicBlock<T, 2> *>> &BlockIndexPtr = getAllOldBlockIndexPtrs();
  BlockIndexPtr.clear();
  _IndexExchanged = !_IndexExchanged;
#ifdef MPI_ENABLED
  if (rcb) {
    flbgeo::rcbAssignBlocks(getAllBasicBlocks(), ProcessNum, BlockIndex);
  } else {
    BlockIndex.resize(ProcessNum);
    // map block's cell num to block id
    std::vector<std::pair<std::size_t, int>> BlockId_CellNum;
    for (BasicBlock<T, 2> &block : getAllBasicBlocks()) {
      BlockId_CellNum.emplace_back(std::make_pair(block.getN(), block.getBlockId()));
    }
    // sort blocks by number of cells in descending order
    std::sort(BlockId_CellNum.begin(), BlockId_CellNum.end(),
              [](const std::pair<std::size_t, int> &a,
                 const std::pair<std::size_t, int> &b) { return a.first > b.first; });
    // divide blocks into ProcessNum parts, each part has number of cells as close as
    // possible: a greedy algorithm
    for (std::pair<std::size_t, int> &pair : BlockId_CellNum) {
      int blockid = pair.second;
      // in std::vector<std::vector<int>> BlockIndex, find the part with smallest sum
      std::size_t minsum = std::numeric_limits<std::size_t>::max();
      int minidx = 0;
      for (int i = 0; i < ProcessNum; ++i) {
        std::size_t sum = 0;
        for (int id : BlockIndex[i]) {
          sum += getAllBasicBlock(static_cast<std::size_t>(id)).getN();
        }
        if (sum < minsum) {
          minsum = sum;
          minidx = i;
        }
      }
      // add blockid to vector with minidx
      BlockIndex[minidx].push_back(blockid);
    }
  }
#else
  BlockIndex.resize(1);
  for (BasicBlock<T, 2> &block : getAllBasicBlocks()) {
    BlockIndex[0].push_back(block.getBlockId());
  }
#endif
  BlockIndexPtr.resize(BlockIndex.size());
  for (std::size_t i = 0; i < BlockIndex.size(); ++i) {
    for (int id : BlockIndex[i]) {
      BlockIndexPtr[i].push_back(&getAllBasicBlock(static_cast<std::size_t>(id)));
    }
  }

#ifdef MPI_ENABLED
  SetupMPINbrs();
  // print info
  MPI_RANK(0)
  std::cout << "[LoadBalancing result]: " << "\n";
  std::cout << "Rank:     ";
  for (std::size_t i = 0; i < BlockIndex.size(); ++i) {
    std::cout << i << " | " ;
  }
  std::cout << std::endl;
  std::cout << "BlockNum: ";
  for (std::size_t i = 0; i < BlockIndex.size(); ++i) {
    std::cout << BlockIndex[i].size() << " | ";
  }
  std::cout << std::endl;
#endif
}

#ifdef MPI_ENABLED

template <typename T>
void BlockGeometryHelper2D<T>::SetupMPINbrs() {
  flbcomm::checkTagBudget(mpi().getTagUpperBound());
  _MPIBlockNbrs.clear();
  _MPIBlockNbrs.resize(getAllBasicBlocks().size(), std::vector<std::pair<int, int>>{});
  for (std::size_t iRank = 0; iRank < getAllBlockIndices().size(); ++iRank) {
    for (int blockid : getAllBlockIndices()[iRank]) {
      std::vector<std::pair<int, int>> &nbrsvec = _MPIBlockNbrs[blockid];
      // A neighbor can lie beyond the first halo layer when overlap > 1:
      // full-overlap (All) exchange needs every block that overlaps it.
      const BasicBlock<T, 2> block =
          getAllBasicBlock(static_cast<std::size_t>(blockid))
              .getExtBlock(getOverlap());
      // for all blocks in all ranks except iRank
      for (std::size_t nRank = 0; nRank < getAllBlockIndices().size(); ++nRank) {
        if (nRank != iRank) {
          for (int nblockid : getAllBlockIndices()[nRank]) {
            // The neighbor side is tested against its base block.
            const BasicBlock<T, 2> nbaseblock = getAllBasicBlock(static_cast<std::size_t>(nblockid));
            if (isOverlapped(block, nbaseblock))
              nbrsvec.push_back(std::make_pair(nRank, nblockid));
          }
        }
      }
    }
  }
}

template <typename T>
int BlockGeometryHelper2D<T>::whichRank(int blockid) {
  for (std::size_t iRank = 0; iRank < getAllBlockIndices().size(); ++iRank) {
    for (int id : getAllBlockIndices()[iRank]) {
      if (id == blockid) return static_cast<int>(iRank);
    }
  }
  return -1;
}

#endif

template <typename T>
void BlockGeometryHelper2D<T>::TagRefineLayer(std::vector<std::uint8_t> &refine, bool &refined) {
  UpdateMaxLevel();
  // Refine every active cell block up to the level limit and keep one ring of
  // cell blocks around it at that level.  The old tag-only step could leave an
  // active cell in a coarse block or the buffer one level short, putting the
  // CA stencil next to a lower-level boundary.
  std::vector<std::uint8_t> target(CellsN, std::uint8_t(0));
  for (int celly = 0; celly < CellsNy; ++celly) {
    for (int cellx = 0; cellx < CellsNx; ++cellx) {
      const int cellid = celly * CellsNx + cellx;
      if (!static_cast<bool>(refine[cellid])) continue;
      for (int dy = -1; dy <= 1; ++dy) {
        const int ny = celly + dy;
        if (ny < 0 || ny >= CellsNy) continue;
        for (int dx = -1; dx <= 1; ++dx) {
          const int nx = cellx + dx;
          if (nx < 0 || nx >= CellsNx) continue;
          const int nid = ny * CellsNx + nx;
          target[nid] = _LevelLimit;
        }
      }
    }
  }
  for (int id = 0; id < CellsN; ++id) {
    const std::uint8_t level = _BlockCells[id].getLevel();
    if (level < target[id]) {
      _BlockCells[id].refine(static_cast<std::uint8_t>(target[id] - level));
      refined = true;
    }
  }
  UpdateMaxLevel();
}

template <typename T>
void BlockGeometryHelper2D<T>::CheckRefine() {
  Refine();
  UpdateMaxLevel();
  // refine one additional layer if has neighbor with 2 lower level
  // tag cells to be refined
  for (std::uint8_t level = _MaxLevel; level > std::uint8_t(1); --level) {
    for (int celly = 1; celly < CellsNy - 1; ++celly) {
      for (int cellx = 1; cellx < CellsNx - 1; ++cellx) {
        int cellid = celly * CellsNx + cellx;
        if (_BlockCells[cellid].getLevel() == level) {
          for (int delta : Delta_Cellidx) {
            int ncellid = cellid + delta;
            if (_BlockCells[ncellid].getLevel() < (level - std::uint8_t(1)) &&
                util::isFlag(static_cast<CellTagType>(_BlockCellTags[ncellid]), static_cast<CellTagType>(BlockCellTag::none))) {
              _BlockCellTags[ncellid] = BlockCellTag::refine;
            }
          }
        }
      }
    }
    Refine();
  }
}

template <typename T>
void BlockGeometryHelper2D<T>::Refine() {
  for (int i = 0; i < CellsN; ++i) {
    if (util::isFlag(static_cast<CellTagType>(_BlockCellTags[i]), static_cast<CellTagType>(BlockCellTag::refine))) {
      _BlockCells[i].refine();
      // reset tag
      _BlockCellTags[i] = BlockCellTag::none;
    }
  }
}
