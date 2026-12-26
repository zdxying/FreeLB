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

// block_geometry3d_helper.hh
// BlockGeometryHelper3D construction, blocks, refine and cleanup (included by block_geometry3d.hh)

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
#include "lbm/lattice_set.h"
// FaceNbrInfo / buildFaceNbrInfos used by AddVoidCellLayer
#include "geometry/block_geometry3d_decomp.hh"

// --- helper functions ---
template <typename T>
bool IsInside(Octree<T>* tree, const BasicBlock<T, 3> &block) {
  for (int z = 0; z < block.getNz(); ++z) {
    for (int y = 0; y < block.getNy(); ++y) {
      for (int x = 0; x < block.getNx(); ++x) {
        const Vector<T, 3> vox = block.getVoxel(Vector<int, 3>{x, y, z});
        // get the node containing the voxel
        Octree<T>* node = tree->find(vox);
        if (node != nullptr) {
          // check if it is a [leaf] node and if it is [inside]
          if (node->isLeaf() && node->getInside()) {
            return true;
          }
        }
      }
    }
  }
  return false;
}
template <typename T>
bool hasOutSideCell(Octree<T>* tree, const BasicBlock<T, 3> &block) {
  for (int z = 0; z < block.getNz(); ++z) {
    for (int y = 0; y < block.getNy(); ++y) {
      for (int x = 0; x < block.getNx(); ++x) {
        const Vector<T, 3> vox = block.getVoxel(Vector<int, 3>{x, y, z});
        // get the node containing the voxel
        Octree<T>* node = tree->find(vox);
        if (node == nullptr) {
          return true;
        } else if (node->isLeaf() && !node->getInside()) {
          return true;
        }
      }
    }
  }
  return false;
}

// BlockGeometryHelper3D


template <typename T>
BlockGeometryHelper3D<T>::BlockGeometryHelper3D(int Nx, int Ny, int Nz,
                                                const AABB<T, 3> &AABBs, T voxelSize,
                                                int blockcelllen, int olap, int ext, bool useblockcell,
                                                std::uint8_t llimit)
  : BasicBlock<T, 3>(
      voxelSize, AABBs.getExtended(Vector<T, 3>{voxelSize * olap}),
      AABB<int, 3>(Vector<int, 3>{0}, Vector<int, 3>{Nx - 1 + 2*olap, Ny - 1 + 2*olap, Nz - 1 + 2*olap})),
    _BaseBlock(voxelSize, AABBs,
                AABB<int, 3>(Vector<int, 3>{olap}, Vector<int, 3>{Nx - 1 + olap, Ny - 1 + olap, Nz - 1 + olap})),
    BlockCellLen(blockcelllen), _Overlap(olap), _Ext(ext), _LevelLimit(llimit), _MaxLevel(std::uint8_t(0)), 
    _Exchanged(true), _IndexExchanged(true) {
  if (BlockCellLen < 4) {
    std::cerr << "BlockGeometryHelper3D<T>, BlockCellLen < 4" << std::endl;
  }

  if (useblockcell){
    CellsNx = std::ceil(T(_BaseBlock.getNx()) / T(BlockCellLen));
    CellsNy = std::ceil(T(_BaseBlock.getNy()) / T(BlockCellLen));
    CellsNz = std::ceil(T(_BaseBlock.getNz()) / T(BlockCellLen));
    CellsN = CellsNx * CellsNy * CellsNz;

    Vector<int, 3> Projection{1, CellsNx, CellsNx * CellsNy};

    Delta_Cellidx = make_Array<int, D3Q27<T>::q - 1>(
      [&](int i) { return D3Q27<T>::c[i + 1] * Projection; });

    CreateBlockCells();
  } else {
    std::vector<BasicBlock<T, 3>> &BasicBlocks = getAllOldBasicBlocks();
    BasicBlocks.clear();
    _Exchanged = !_Exchanged;
  InvalidateBlockIndexPtrs();
    BasicBlocks.push_back(_BaseBlock);
  }
}

template <typename T>
BlockGeometryHelper3D<T>::BlockGeometryHelper3D(const StlReader<T>& reader, int blockcelllen, 
  int olap, int ext, bool useblockcell, std::uint8_t llimit)
  : BasicBlock<T, 3>(
      reader.getVoxelSize(), 
      reader.getMesh().getAABB().getExtended((olap+ext)*reader.getVoxelSize()),
      AABB<int, 3>(
        Vector<int, 3>{}, 
        Vector<int, 3>{
          int(std::ceil(reader.getMesh().getMax_Min()[0] / reader.getVoxelSize())) + 2*(olap+ext) - 1, 
          int(std::ceil(reader.getMesh().getMax_Min()[1] / reader.getVoxelSize())) + 2*(olap+ext) - 1,
          int(std::ceil(reader.getMesh().getMax_Min()[2] / reader.getVoxelSize())) + 2*(olap+ext) - 1})),
    _BaseBlock(
      reader.getVoxelSize(), 
      reader.getMesh().getAABB().getExtended(ext*reader.getVoxelSize()),
      AABB<int, 3>(
        Vector<int, 3>{olap}, 
        Vector<int, 3>{
          int(std::ceil(reader.getMesh().getMax_Min()[0] / reader.getVoxelSize())) + (olap+2*ext) - 1, 
          int(std::ceil(reader.getMesh().getMax_Min()[1] / reader.getVoxelSize())) + (olap+2*ext) - 1,
          int(std::ceil(reader.getMesh().getMax_Min()[2] / reader.getVoxelSize())) + (olap+2*ext) - 1})),
    BlockCellLen(blockcelllen), _Overlap(olap), _Ext(ext), _LevelLimit(llimit), _MaxLevel(std::uint8_t(0)), 
    _Exchanged(true), _IndexExchanged(true), _Reader(&reader) {
  if (BlockCellLen < 4) {
    std::cerr << "BlockGeometryHelper3D<T>, BlockCellLen < 4" << std::endl;
  }

  if (useblockcell){
    CellsNx = std::ceil(T(_BaseBlock.getNx()) / T(BlockCellLen));
    CellsNy = std::ceil(T(_BaseBlock.getNy()) / T(BlockCellLen));
    CellsNz = std::ceil(T(_BaseBlock.getNz()) / T(BlockCellLen));
    CellsN = CellsNx * CellsNy * CellsNz;

    // correct the mesh size by CellsNx, CellsNy, CellsNz
    int NewNx = CellsNx * BlockCellLen;
    int NewNy = CellsNy * BlockCellLen;
    int NewNz = CellsNz * BlockCellLen;
    T MeshSizeX = NewNx * _BaseBlock.getVoxelSize();
    T MeshSizeY = NewNy * _BaseBlock.getVoxelSize();
    T MeshSizeZ = NewNz * _BaseBlock.getVoxelSize();

    // ext is already included in the _BaseBlock, CellsNx, CellsNy, CellsNz
    static_cast<BasicBlock<T, 3>&>(*this) = BasicBlock<T, 3>(
      reader.getVoxelSize(), 
      AABB<T, 3>(reader.getMesh().getMin() - (olap+ext)*reader.getVoxelSize(), 
                reader.getMesh().getMin() - (olap+ext)*reader.getVoxelSize() + Vector<T, 3>{MeshSizeX, MeshSizeY, MeshSizeZ} + 2*olap*reader.getVoxelSize()),
      AABB<int, 3>(Vector<int, 3>{}, 
                  Vector<int, 3>{NewNx + 2*olap-1, NewNy + 2*olap-1, NewNz + 2*olap-1}));
    _BaseBlock = BasicBlock<T, 3>(
      reader.getVoxelSize(), 
      AABB<T, 3>(reader.getMesh().getMin() - ext*reader.getVoxelSize(), 
                reader.getMesh().getMin() - ext*reader.getVoxelSize() + Vector<T, 3>{MeshSizeX, MeshSizeY, MeshSizeZ}),
      AABB<int, 3>(Vector<int, 3>{olap}, 
                  Vector<int, 3>{NewNx + olap-1, NewNy + olap-1, NewNz + olap-1}));

    // end correct

    Vector<int, 3> Projection{1, CellsNx, CellsNx * CellsNy};

    Delta_Cellidx = make_Array<int, D3Q27<T>::q - 1>(
      [&](int i) { return D3Q27<T>::c[i + 1] * Projection; });

    CreateBlockCells();
    TagBlockCells(reader);
  } else {
    // even if we do not use block cell, BasicBlock<T, 3> and _BaseBlock should be corrected
    // to make mesh size = integer multiple of voxel size
    const int Nx = _BaseBlock.getNx();
    const int Ny = _BaseBlock.getNy();
    const int Nz = _BaseBlock.getNz();
    const T voxsize = _BaseBlock.getVoxelSize();
    const T meshNx = Nx * voxsize;
    const T meshNy = Ny * voxsize;
    const T meshNz = Nz * voxsize;

    static_cast<BasicBlock<T, 3>&>(*this) = BasicBlock<T, 3>(
      voxsize, 
      AABB<T, 3>(reader.getMesh().getMin() - (olap+ext)*voxsize, 
                reader.getMesh().getMin() - (olap+ext)*voxsize + Vector<T, 3>{meshNx, meshNy, meshNz} + 2*olap*voxsize),
      AABB<int, 3>(Vector<int, 3>{}, 
                  Vector<int, 3>{Nx + 2*olap-1, Ny + 2*olap-1, Nz + 2*olap-1}));
    
    _BaseBlock = BasicBlock<T, 3>(
      voxsize, 
      AABB<T, 3>(reader.getMesh().getMin() - ext*voxsize, 
                reader.getMesh().getMin() - ext*voxsize + Vector<T, 3>{meshNx, meshNy, meshNz}),
      AABB<int, 3>(Vector<int, 3>{olap}, 
                  Vector<int, 3>{Nx + olap-1, Ny + olap-1, Nz + olap-1}));

    std::vector<BasicBlock<T, 3>> &BasicBlocks = getAllOldBasicBlocks();
    BasicBlocks.clear();
    _Exchanged = !_Exchanged;
  InvalidateBlockIndexPtrs();
    BasicBlocks.push_back(_BaseBlock);
  }
}

template <typename T>
BlockGeometryHelper3D<T>::BlockGeometryHelper3D(const BlockReader<T,3>& blockreader, bool useReaderOlap) 
    : BasicBlock<T, 3>(blockreader.getBasicBlock()), _BaseBlock(blockreader.getBaseBlock()), 
      BlockCellLen(0), _Overlap(1), _Ext(0), _LevelLimit(std::uint8_t{}), _MaxLevel(blockreader.getMaxLevel()),
      _Exchanged(true), _IndexExchanged(true) {
  // create new blocks on relatively older blocks
  std::vector<BasicBlock<T, 3>> &BasicBlocks = getAllOldBasicBlocks();
  BasicBlocks.clear();
  // now old blocks become new blocks
  _Exchanged = !_Exchanged;
  InvalidateBlockIndexPtrs();
  // create blocks from Block Reader
  int iblock{};
  for (const BasicBlock<T, 3> &baseblock : blockreader.getBlocks()) {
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
void BlockGeometryHelper3D<T>::CreateBlockCells() {
  _BlockCells.clear();
  _BlockCellTags.clear();
  // buffer vector to store cell aabbs
  std::vector<AABB<int, 3>> AABBCells;
  AABBCells.reserve(CellsN);
  // divide base block into cell aabbs
  _BaseBlock.getIdxBlock().divide(CellsNx, CellsNy, CellsNz, AABBCells);
  // create cell blocks from cell aabbs
  _BlockCells.reserve(CellsN);
  int blockid = 0;
  const T voxsize = BasicBlock<T, 3>::getVoxelSize();
  Vector<T, 3> _Min = BasicBlock<T, 3>::_min;
  for (const AABB<int, 3> &aabbcell : AABBCells) {
    Vector<T, 3> MIN = aabbcell.getMin() * voxsize + _Min;
    Vector<T, 3> MAX = (aabbcell.getMax() + Vector<T, 3>{T(1)}) * voxsize + _Min;
    AABB<T, 3> aabb(MIN, MAX);
    _BlockCells.emplace_back(voxsize, aabb, aabbcell, blockid);
    _BlockCellTags.emplace_back(BlockCellTag::none);
    ++blockid;
  }
}

template <typename T>
void BlockGeometryHelper3D<T>::TagBlockCells(const StlReader<T>& reader) {
  Octree<T>* tree = reader.getTree();
  std::size_t i{};
  for (const BasicBlock<T, 3> &blockcell : _BlockCells) {
    if (IsInside(tree, blockcell)) _BlockCellTags[i] = BlockCellTag::inside;
    ++i;
  }
}
template <typename T>
void BlockGeometryHelper3D<T>::TagBlockCells(std::uint8_t voidflag) {
  std::size_t i{};
  for (const BasicBlock<T, 3> &blockcell : _BlockCells) {
    
    bool has_stl = false;
    for (int z = 0; z < blockcell.getNz(); ++z) {
      for (int y = 0; y < blockcell.getNy(); ++y) {
        for (int x = 0; x < blockcell.getNx(); ++x) {
          const Vector<T, 3> vox = blockcell.getVoxel(Vector<int, 3>{x, y, z});
          if (_FlagField[vox] != voidflag) {
            has_stl = true;
            goto check_has_stl;
          }
        }
      }
    }
    check_has_stl:
    if (has_stl) {
      _BlockCellTags[i] = BlockCellTag::inside;
    }
    ++i;
  }
}


template <typename T>
void BlockGeometryHelper3D<T>::UpdateMaxLevel() {
  _MaxLevel = std::uint8_t(0);
  for (const BasicBlock<T, 3> &block : _BlockCells) {
    if (block.getLevel() > _MaxLevel) _MaxLevel = block.getLevel();
  }
}

template <typename T>
void BlockGeometryHelper3D<T>::CreateBlocks(bool CreateFromInsideTag, bool outputinfo) {
  // collect info
  std::vector<std::size_t> BlockCellNumVec;

  // create new blocks on relatively older blocks
  std::vector<BasicBlock<T, 3>> &BasicBlocks = getAllOldBasicBlocks();
  BasicBlocks.clear();
  // now old blocks become new blocks
  _Exchanged = !_Exchanged;
  InvalidateBlockIndexPtrs();
  // buffer array visited
  bool *visited = new bool[CellsN];
  std::fill(visited, visited + CellsN, false);
  // create blocks
  int blockid = 0;
  int XY = CellsNx * CellsNy;
  for (int k = 0; k < CellsNz; ++k) {
    for (int j = 0; j < CellsNy; ++j) {
      for (int i = 0; i < CellsNx; ++i) {
        std::size_t id = i + j * CellsNx + k * XY;
        if (CreateFromInsideTag && !util::isFlag(_BlockCellTags[id], BlockCellTag::inside)) {
          continue;
        }
        if (visited[id]) {
          continue;
        }
        // get level
        std::uint8_t level = _BlockCells[id].getLevel();
        T voxsize = _BlockCells[id].getVoxelSize();
        Vector<int, 3> NewMesh = _BlockCells[id].getMesh();

        // expand block along x
        int Nx = 1;
        while (i + Nx < CellsNx) {
          std::size_t tempid = id + Nx;
          if (_BlockCells[tempid].getLevel() != level || visited[tempid]) {
            break;
          }
          if (CreateFromInsideTag && !util::isFlag(_BlockCellTags[tempid], BlockCellTag::inside)) {
            break;
          }
          NewMesh[0] += _BlockCells[tempid].getNx();
          ++Nx;
        }

        // expand block along y
        int Ny = 1;
        while (j + Ny < CellsNy) {
          std::size_t startid = id + Ny * CellsNx;
          for (int iNx = 0; iNx < Nx; ++iNx) {
            std::size_t tempid = startid + iNx;
            if (_BlockCells[tempid].getLevel() != level || visited[tempid]) {
              goto end_y_expansion;
            }
            if (CreateFromInsideTag && !util::isFlag(_BlockCellTags[tempid], BlockCellTag::inside)) {
              goto end_y_expansion;
            }
          }
          NewMesh[1] += _BlockCells[startid].getNy();
          ++Ny;
        }
      end_y_expansion:
        // expand block along z
        int Nz = 1;
        while (k + Nz < CellsNz) {
          for (int jNy = 0; jNy < Ny; ++jNy) {
            std::size_t startid = id + jNy * CellsNx + Nz * XY;
            for (int iNx = 0; iNx < Nx; ++iNx) {
              std::size_t tempid = startid + iNx;
              if (_BlockCells[tempid].getLevel() != level || visited[tempid]) {
                goto end_z_expansion;
              }
              if (CreateFromInsideTag && !util::isFlag(_BlockCellTags[tempid], BlockCellTag::inside)) {
                goto end_z_expansion;
              }
            }
          }
          NewMesh[2] += _BlockCells[id + Nz * XY].getNz();
          ++Nz;
        }
      end_z_expansion:

        BlockCellNumVec.push_back(Nx * Ny * Nz);
        // create block
        Vector<int, 3> Ext = BlockCellLen * Vector<int, 3>{Nx, Ny, Nz};
        Vector<int, 3> min = _BlockCells[id].getIdxBlock().getMin();
        Vector<int, 3> max = min + Ext - Vector<int, 3>{1};
        AABB<int, 3> idxblock(min, max);
        Vector<T, 3> MIN = _BlockCells[id].getMin();
        int ratio = static_cast<int>(std::pow(2, static_cast<int>(level)));
        Vector<T, 3> MAX = Ext * voxsize * ratio + MIN;
        AABB<T, 3> block(MIN, MAX);
        BasicBlocks.emplace_back(level, voxsize, blockid, block, idxblock, NewMesh);
        blockid++;
        // set visited
        for (int kk = 0; kk < Nz; ++kk) {
          for (int jj = 0; jj < Ny; ++jj) {
            std::size_t tempid = id + jj * CellsNx + kk * XY;
            for (int ii = 0; ii < Nx; ++ii) {
              visited[tempid + ii] = true;
            }
          }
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

  if (!outputinfo) return;
  MPI_RANK(0)
  std::cout << "[BlockGeometryHelper3D<T>::CreateBlocks]:\n" 
            << "  Created " << BasicBlocks.size() << " Blocks\n"
            << "  [BlockCell Num]: \n" 
            << "    min: " << min << ", max: " << max << ", average: " << aver << std::endl;
}

template <typename T>
void BlockGeometryHelper3D<T>::CreateBlocks(int blockXNum, int blockYNum, int blockZNum) {
  // create new blocks on relatively older blocks
  std::vector<BasicBlock<T, 3>> &BasicBlocks = getAllOldBasicBlocks();
  BasicBlocks.clear();
  // now old blocks become new blocks
  _Exchanged = !_Exchanged;
  InvalidateBlockIndexPtrs();
  // divide blocks manually
  DivideBlock3D(_BaseBlock, blockXNum, blockYNum, blockZNum, BasicBlocks);
}

template <typename T>
template <typename Func>
void BlockGeometryHelper3D<T>::forEachBlockCell(const Func& func) {
  for (BasicBlock<T, 3> &block : _BlockCells) {
    func(block);
  }
}



template <typename T>
void BlockGeometryHelper3D<T>::Init(int blockcelllen) {
  if (blockcelllen < 4) {
    std::cerr << "BlockGeometryHelper3D<T>, BlockCellLen < 4" << std::endl;
  }
  // clear all vectors
  _BasicBlocks0.clear();
  _BasicBlocks1.clear();
  InvalidateBlockIndexPtrs();
  static_cast<BasicBlock<T, 3>&>(*this) = BasicBlock<T, 3>(
    _Reader->getVoxelSize(), 
    _Reader->getMesh().getAABB().getExtended((_Overlap+_Ext) * _Reader->getVoxelSize()),
    AABB<int, 3>(
      Vector<int, 3>{}, 
      Vector<int, 3>{
        int(std::ceil(_Reader->getMesh().getMax_Min()[0] / _Reader->getVoxelSize())) + 2*(_Overlap+_Ext) - 1, 
        int(std::ceil(_Reader->getMesh().getMax_Min()[1] / _Reader->getVoxelSize())) + 2*(_Overlap+_Ext) - 1,
        int(std::ceil(_Reader->getMesh().getMax_Min()[2] / _Reader->getVoxelSize())) + 2*(_Overlap+_Ext) - 1}));
  _BaseBlock = BasicBlock<T, 3>(
    _Reader->getVoxelSize(), 
    _Reader->getMesh().getAABB().getExtended(_Ext*_Reader->getVoxelSize()),
    AABB<int, 3>(
      Vector<int, 3>{_Overlap}, 
      Vector<int, 3>{
        int(std::ceil(_Reader->getMesh().getMax_Min()[0] / _Reader->getVoxelSize())) + (_Overlap+2*_Ext) - 1, 
        int(std::ceil(_Reader->getMesh().getMax_Min()[1] / _Reader->getVoxelSize())) + (_Overlap+2*_Ext) - 1,
        int(std::ceil(_Reader->getMesh().getMax_Min()[2] / _Reader->getVoxelSize())) + (_Overlap+2*_Ext) - 1}));
  
                
  BlockCellLen = blockcelllen;
  _Exchanged = true;
  _IndexExchanged = true;
  
  CellsNx = std::ceil(T(_BaseBlock.getNx()) / T(BlockCellLen));
  CellsNy = std::ceil(T(_BaseBlock.getNy()) / T(BlockCellLen));
  CellsNz = std::ceil(T(_BaseBlock.getNz()) / T(BlockCellLen));
  CellsN = CellsNx * CellsNy * CellsNz;

  // correct the mesh size by CellsNx, CellsNy, CellsNz
  int NewNx = CellsNx * BlockCellLen;
  int NewNy = CellsNy * BlockCellLen;
  int NewNz = CellsNz * BlockCellLen;
  T MeshSizeX = NewNx * _BaseBlock.getVoxelSize();
  T MeshSizeY = NewNy * _BaseBlock.getVoxelSize();
  T MeshSizeZ = NewNz * _BaseBlock.getVoxelSize();

  // _Ext is already included in the _BaseBlock, CellsNx, CellsNy, CellsNz
  static_cast<BasicBlock<T, 3>&>(*this) = BasicBlock<T, 3>(
    _Reader->getVoxelSize(), 
    AABB<T, 3>(_Reader->getMesh().getMin() - (_Overlap+_Ext)*_Reader->getVoxelSize(), 
               _Reader->getMesh().getMin() - (_Overlap+_Ext)*_Reader->getVoxelSize() + Vector<T, 3>{MeshSizeX, MeshSizeY, MeshSizeZ} + 2*_Overlap*_Reader->getVoxelSize()),
    AABB<int, 3>(Vector<int, 3>{}, 
                 Vector<int, 3>{NewNx + 2*_Overlap-1, NewNy + 2*_Overlap-1, NewNz + 2*_Overlap-1}));
  _BaseBlock = BasicBlock<T, 3>(
    _Reader->getVoxelSize(), 
    AABB<T, 3>(_Reader->getMesh().getMin() - _Ext*_Reader->getVoxelSize(), 
               _Reader->getMesh().getMin() - _Ext*_Reader->getVoxelSize() + Vector<T, 3>{MeshSizeX, MeshSizeY, MeshSizeZ}),
    AABB<int, 3>(Vector<int, 3>{_Overlap}, 
                 Vector<int, 3>{NewNx + _Overlap-1, NewNy + _Overlap-1, NewNz + _Overlap-1}));

  // end correct

  Vector<int, 3> Projection{1, CellsNx, CellsNx * CellsNy};

  Delta_Cellidx = make_Array<int, D3Q27<T>::q - 1>(
    [&](int i) { return D3Q27<T>::c[i + 1] * Projection; });

  CreateBlockCells();
  TagBlockCells();
}


template <typename T>
void BlockGeometryHelper3D<T>::LoadBalancing(int ProcessNum, bool rcb) {
  std::vector<std::vector<int>> &BlockIndex = getAllOldBlockIndices();
  BlockIndex.clear();
  std::vector<std::vector<BasicBlock<T, 3> *>> &BlockIndexPtr = getAllOldBlockIndexPtrs();
  BlockIndexPtr.clear();
  _IndexExchanged = !_IndexExchanged;
#ifdef MPI_ENABLED
  if (rcb) {
    flbgeo::rcbAssignBlocks(getAllBasicBlocks(), ProcessNum, BlockIndex);
  } else {
    BlockIndex.resize(ProcessNum);
    // map block's cell num to block id
    std::vector<std::pair<std::size_t, int>> BlockId_CellNum;
    for (BasicBlock<T, 3> &block : getAllBasicBlocks()) {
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
  for (BasicBlock<T, 3> &block : getAllBasicBlocks()) {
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
    std::cout << i << " | ";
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
void BlockGeometryHelper3D<T>::SetupMPINbrs() {
  flbcomm::checkTagBudget(mpi().getTagUpperBound());
  _MPIBlockNbrs.clear();
  _MPIBlockNbrs.resize(getAllBasicBlocks().size(), std::vector<std::pair<int, int>>{});
  for (std::size_t iRank = 0; iRank < getAllBlockIndices().size(); ++iRank) {
    for (int blockid : getAllBlockIndices()[iRank]) {
      std::vector<std::pair<int, int>> &nbrsvec = _MPIBlockNbrs[blockid];
      // A neighbor can lie beyond the first halo layer when overlap > 1:
      // full-overlap (All) exchange needs every block that overlaps it.
      const BasicBlock<T, 3> block =
          getAllBasicBlock(static_cast<std::size_t>(blockid))
              .getExtBlock(getOverlap());
      // for all blocks in all ranks except iRank
      for (std::size_t nRank = 0; nRank < getAllBlockIndices().size(); ++nRank) {
        if (nRank != iRank) {
          for (int nblockid : getAllBlockIndices()[nRank]) {
            // The neighbor side is tested against its base block.
            const BasicBlock<T, 3> nbaseblock = getAllBasicBlock(static_cast<std::size_t>(nblockid));
            if (isOverlapped(block, nbaseblock))
              nbrsvec.push_back(std::make_pair(nRank, nblockid));
          }
        }
      }
    }
  }
}

template <typename T>
int BlockGeometryHelper3D<T>::whichRank(int blockid) {
  for (std::size_t iRank = 0; iRank < getAllBlockIndices().size(); ++iRank) {
    for (int id : getAllBlockIndices()[iRank]) {
      if (id == blockid) return static_cast<int>(iRank);
    }
  }
  return -1;
}

#endif

template <typename T>
void BlockGeometryHelper3D<T>::TagRefineLayer(std::vector<std::uint8_t> &refine, bool &refined) {
  UpdateMaxLevel();
  // refine one additional layer if has neighbor with lower level
  // tag cells to be refined
  int XY = CellsNx * CellsNy;
  for (std::uint8_t level = _MaxLevel; level > std::uint8_t(0); --level) {
    for (int cellz = 1; cellz < CellsNz - 1; ++cellz) {
      for (int celly = 1; celly < CellsNy - 1; ++celly) {
        for (int cellx = 1; cellx < CellsNx - 1; ++cellx) {
          int cellid = celly * CellsNx + cellx + cellz * XY;
          if (static_cast<bool>(refine[cellid])) {
            if (_BlockCells[cellid].getLevel() == level) {
              for (int delta : Delta_Cellidx) {
                int ncellid = cellid + delta;
                if (_BlockCells[ncellid].getLevel() < level &&
                    util::isFlag(static_cast<CellTagType>(_BlockCellTags[ncellid]), static_cast<CellTagType>(BlockCellTag::none))) {
                  _BlockCellTags[ncellid] = BlockCellTag::refine;
                  refined = true;
                }
              }
            }
          }
        }
      }
    }
  }
}

template <typename T>
void BlockGeometryHelper3D<T>::CheckRefine() {
  Refine();
  UpdateMaxLevel();
  // refine one additional layer if has neighbor with 2 lower level
  // tag cells to be refined
  int XY = CellsNx * CellsNy;
  for (std::uint8_t level = _MaxLevel; level > std::uint8_t(1); --level) {
    for (int cellz = 1; cellz < CellsNz - 1; ++cellz) {
      for (int celly = 1; celly < CellsNy - 1; ++celly) {
        for (int cellx = 1; cellx < CellsNx - 1; ++cellx) {
          int cellid = celly * CellsNx + cellx + cellz * XY;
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
    }
    Refine();
  }
}

template <typename T>
void BlockGeometryHelper3D<T>::Refine() {
  for (int i = 0; i < CellsN; ++i) {
    if (util::isFlag(static_cast<CellTagType>(_BlockCellTags[i]), static_cast<CellTagType>(BlockCellTag::refine))) {
      _BlockCells[i].refine();
      // reset tag
      _BlockCellTags[i] = BlockCellTag::none;
    }
  }
}

template <typename T>
void BlockGeometryHelper3D<T>::RemoveUnusedCells(const StlReader<T>& reader, bool outputinfo) {

  Octree<T>* tree = reader.getTree();
  std::vector<BasicBlock<T, 3>> &BasicBlocks = getAllBasicBlocks();

  std::size_t Total{};
  for (const BasicBlock<T, 3> &block : BasicBlocks) {
    Total += block.getN();
  }

  // statistics
  std::size_t totalremoved{};

  for (BasicBlock<T, 3> &block : BasicBlocks) {
    // if contains cell outside of the geometry, test if it could be shrinked
    if (hasOutSideCell(tree, block)) {
      // 1. XN face, shrink along +x direction
      int xnlayer{};
      for (int ix = 0; ix < block.getNx() - _Overlap; ++ix) {
        // find if all cells on YZ plane are OUTSIDE
        bool alloutside = true;
        for (int iz = 0; iz < block.getNz(); ++iz) {
          for (int iy = 0; iy < block.getNy(); ++iy) {
            const Vector<int, 3> locidx{ix, iy, iz};
            const Vector<T, 3> vox = block.getVoxel(locidx);
            Octree<T>* node = tree->find(vox);
            if (node != nullptr) {
              if (node->isLeaf() && node->getInside()) {
                alloutside = false;
                goto xncheckalloutside;
              }
            }
          }
        }
        xncheckalloutside:
        if (!alloutside) {
          break;
        } else {
          ++xnlayer;
        }
      }
      xnlayer -= _Ext;
      if (xnlayer > 0) {
        totalremoved += xnlayer * block.getNy() * block.getNz();
        block.resize(-xnlayer, NbrDirection::XN);
      }

      // 2. XP face, shrink along -x direction
      int xplayer{};
      for (int ix = block.getNx() - 1; ix >= _Overlap; --ix) {
        // find if all cells on YZ plane are OUTSIDE
        bool alloutside = true;
        for (int iz = 0; iz < block.getNz(); ++iz) {
          for (int iy = 0; iy < block.getNy(); ++iy) {
            const Vector<int, 3> locidx{ix, iy, iz};
            const Vector<T, 3> vox = block.getVoxel(locidx);
            Octree<T>* node = tree->find(vox);
            if (node != nullptr) {
              if (node->isLeaf() && node->getInside()) {
                alloutside = false;
                goto xpcheckalloutside;
              }
            }
          }
        }
        xpcheckalloutside:
        if (!alloutside) {
          break;
        } else {
          ++xplayer;
        }
      }
      xplayer -= _Ext;
      if (xplayer > 0) {
        totalremoved += xplayer * block.getNy() * block.getNz();
        block.resize(-xplayer, NbrDirection::XP);
      }

      // 3. YN face, shrink along +y direction
      int ynlayer{};
      for (int iy = 0; iy < block.getNy() - _Overlap; ++iy) {
        // find if all cells on XZ plane are OUTSIDE
        bool alloutside = true;
        for (int iz = 0; iz < block.getNz(); ++iz) {
          for (int ix = 0; ix < block.getNx(); ++ix) {
            const Vector<int, 3> locidx{ix, iy, iz};
            const Vector<T, 3> vox = block.getVoxel(locidx);
            Octree<T>* node = tree->find(vox);
            if (node != nullptr) {
              if (node->isLeaf() && node->getInside()) {
                alloutside = false;
                goto yncheckalloutside;
              }
            }
          }
        }
        yncheckalloutside:
        if (!alloutside) {
          break;
        } else {
          ++ynlayer;
        }
      }
      ynlayer -= _Ext;
      if (ynlayer > 0) {
        totalremoved += ynlayer * block.getNx() * block.getNz();
        block.resize(-ynlayer, NbrDirection::YN);
      }

      // 4. YP face, shrink along -y direction
      int yplayer{};
      for (int iy = block.getNy() - 1; iy >= _Overlap; --iy) {
        // find if all cells on XZ plane are OUTSIDE
        bool alloutside = true;
        for (int iz = 0; iz < block.getNz(); ++iz) {
          for (int ix = 0; ix < block.getNx(); ++ix) {
            const Vector<int, 3> locidx{ix, iy, iz};
            const Vector<T, 3> vox = block.getVoxel(locidx);
            Octree<T>* node = tree->find(vox);
            if (node != nullptr) {
              if (node->isLeaf() && node->getInside()) {
                alloutside = false;
                goto ypcheckalloutside;
              }
            }
          }
        }
        ypcheckalloutside:
        if (!alloutside) {
          break;
        } else {
          ++yplayer;
        }
      }
      yplayer -= _Ext;
      if (yplayer > 0) {
        totalremoved += yplayer * block.getNx() * block.getNz();
        block.resize(-yplayer, NbrDirection::YP);
      }

      // 5. ZN face, shrink along +z direction
      int znlayer{};
      for (int iz = 0; iz < block.getNz() - _Overlap; ++iz) {
        // find if all cells on XY plane are OUTSIDE
        bool alloutside = true;
        for (int iy = 0; iy < block.getNy(); ++iy) {
          for (int ix = 0; ix < block.getNx(); ++ix) {
            const Vector<int, 3> locidx{ix, iy, iz};
            const Vector<T, 3> vox = block.getVoxel(locidx);
            Octree<T>* node = tree->find(vox);
            if (node != nullptr) {
              if (node->isLeaf() && node->getInside()) {
                alloutside = false;
                goto zncheckalloutside;
              }
            }
          }
        }
        zncheckalloutside:
        if (!alloutside) {
          break;
        } else {
          ++znlayer;
        }
      }
      znlayer -= _Ext;
      if (znlayer > 0) {
        totalremoved += znlayer * block.getNx() * block.getNy();
        block.resize(-znlayer, NbrDirection::ZN);
      }

      // 6. ZP face, shrink along -z direction
      int zplayer{};
      for (int iz = block.getNz() - 1; iz >= _Overlap; --iz) {
        // find if all cells on XY plane are OUTSIDE
        bool alloutside = true;
        for (int iy = 0; iy < block.getNy(); ++iy) {
          for (int ix = 0; ix < block.getNx(); ++ix) {
            const Vector<int, 3> locidx{ix, iy, iz};
            const Vector<T, 3> vox = block.getVoxel(locidx);
            Octree<T>* node = tree->find(vox);
            if (node != nullptr) {
              if (node->isLeaf() && node->getInside()) {
                alloutside = false;
                goto zpcheckalloutside;
              }
            }
          }
        }
        zpcheckalloutside:
        if (!alloutside) {
          break;
        } else {
          ++zplayer;
        }
      }
      zplayer -= _Ext;
      if (zplayer > 0) {
        totalremoved += zplayer * block.getNx() * block.getNy();
        block.resize(-zplayer, NbrDirection::ZP);
      }

    }
  }

  std::size_t TotalR{};
  for (const BasicBlock<T, 3> &block : BasicBlocks) {
    TotalR += block.getN();
  }

  // print statistics
  if (!outputinfo) return;
  MPI_RANK(0)
  std::cout << "[BlockGeometryHelper3D<T>::RemoveUnusedCells]: \n" 
  << "  Removed: " << totalremoved << " cells\n"
  << "  Total CellNum: " << Total << " -> " << TotalR << " cells\n";
}

template <typename T>
void BlockGeometryHelper3D<T>::RemoveUnusedCells(std::uint8_t voidflag, bool outputinfo) {

  std::vector<BasicBlock<T, 3>> &BasicBlocks = getAllBasicBlocks();

  std::size_t Total{};
  for (const BasicBlock<T, 3> &block : BasicBlocks) {
    Total += block.getN();
  }

  // statistics
  std::size_t totalremoved{};

  for (BasicBlock<T, 3> &block : BasicBlocks) {

    // if contains cell outside of the geometry, test if it could be shrinked
    bool has_void = false;
    for (int z = 0; z < block.getNz(); ++z) {
      for (int y = 0; y < block.getNy(); ++y) {
        for (int x = 0; x < block.getNx(); ++x) {
          const Vector<T, 3> vox = block.getVoxel(Vector<int, 3>{x, y, z});
          if (_FlagField[vox] == voidflag) {
            has_void = true;
            goto check_has_void;
          }
        }
      }
    }
    check_has_void:
    if (has_void) {
      // 1. XN face, shrink along +x direction
      int xnlayer{};
      for (int ix = 0; ix < block.getNx() - _Overlap; ++ix) {
        // find if all cells on YZ plane are OUTSIDE
        bool alloutside = true;
        for (int iz = 0; iz < block.getNz(); ++iz) {
          for (int iy = 0; iy < block.getNy(); ++iy) {
            const Vector<T, 3> vox = block.getVoxel(Vector<int, 3>{ix, iy, iz});
            if (_FlagField[vox] != voidflag) {
              alloutside = false;
              goto xncheckalloutside;
            }
          }
        }
        xncheckalloutside:
        if (!alloutside) {
          break;
        } else {
          ++xnlayer;
        }
      }
      xnlayer -= _Ext;
      if (xnlayer > 0) {
        totalremoved += xnlayer * block.getNy() * block.getNz();
        block.resize(-xnlayer, NbrDirection::XN);
      }

      // 2. XP face, shrink along -x direction
      int xplayer{};
      for (int ix = block.getNx() - 1; ix >= _Overlap; --ix) {
        // find if all cells on YZ plane are OUTSIDE
        bool alloutside = true;
        for (int iz = 0; iz < block.getNz(); ++iz) {
          for (int iy = 0; iy < block.getNy(); ++iy) {
            const Vector<T, 3> vox = block.getVoxel(Vector<int, 3>{ix, iy, iz});
            if (_FlagField[vox] != voidflag) {
              alloutside = false;
              goto xpcheckalloutside;
            }
          }
        }
        xpcheckalloutside:
        if (!alloutside) {
          break;
        } else {
          ++xplayer;
        }
      }
      xplayer -= _Ext;
      if (xplayer > 0) {
        totalremoved += xplayer * block.getNy() * block.getNz();
        block.resize(-xplayer, NbrDirection::XP);
      }

      // 3. YN face, shrink along +y direction
      int ynlayer{};
      for (int iy = 0; iy < block.getNy() - _Overlap; ++iy) {
        // find if all cells on XZ plane are OUTSIDE
        bool alloutside = true;
        for (int iz = 0; iz < block.getNz(); ++iz) {
          for (int ix = 0; ix < block.getNx(); ++ix) {
            const Vector<T, 3> vox = block.getVoxel(Vector<int, 3>{ix, iy, iz});
            if (_FlagField[vox] != voidflag) {
              alloutside = false;
              goto yncheckalloutside;
            }
          }
        }
        yncheckalloutside:
        if (!alloutside) {
          break;
        } else {
          ++ynlayer;
        }
      }
      ynlayer -= _Ext;
      if (ynlayer > 0) {
        totalremoved += ynlayer * block.getNx() * block.getNz();
        block.resize(-ynlayer, NbrDirection::YN);
      }

      // 4. YP face, shrink along -y direction
      int yplayer{};
      for (int iy = block.getNy() - 1; iy >= _Overlap; --iy) {
        // find if all cells on XZ plane are OUTSIDE
        bool alloutside = true;
        for (int iz = 0; iz < block.getNz(); ++iz) {
          for (int ix = 0; ix < block.getNx(); ++ix) {
            const Vector<T, 3> vox = block.getVoxel(Vector<int, 3>{ix, iy, iz});
            if (_FlagField[vox] != voidflag) {
              alloutside = false;
              goto ypcheckalloutside;
            }
          }
        }
        ypcheckalloutside:
        if (!alloutside) {
          break;
        } else {
          ++yplayer;
        }
      }
      yplayer -= _Ext;
      if (yplayer > 0) {
        totalremoved += yplayer * block.getNx() * block.getNz();
        block.resize(-yplayer, NbrDirection::YP);
      }

      // 5. ZN face, shrink along +z direction
      int znlayer{};
      for (int iz = 0; iz < block.getNz() - _Overlap; ++iz) {
        // find if all cells on XY plane are OUTSIDE
        bool alloutside = true;
        for (int iy = 0; iy < block.getNy(); ++iy) {
          for (int ix = 0; ix < block.getNx(); ++ix) {
            const Vector<T, 3> vox = block.getVoxel(Vector<int, 3>{ix, iy, iz});
            if (_FlagField[vox] != voidflag) {
              alloutside = false;
              goto zncheckalloutside;
            }
          }
        }
        zncheckalloutside:
        if (!alloutside) {
          break;
        } else {
          ++znlayer;
        }
      }
      znlayer -= _Ext;
      if (znlayer > 0) {
        totalremoved += znlayer * block.getNx() * block.getNy();
        block.resize(-znlayer, NbrDirection::ZN);
      }

      // 6. ZP face, shrink along -z direction
      int zplayer{};
      for (int iz = block.getNz() - 1; iz >= _Overlap; --iz) {
        // find if all cells on XY plane are OUTSIDE
        bool alloutside = true;
        for (int iy = 0; iy < block.getNy(); ++iy) {
          for (int ix = 0; ix < block.getNx(); ++ix) {
            const Vector<T, 3> vox = block.getVoxel(Vector<int, 3>{ix, iy, iz});
            if (_FlagField[vox] != voidflag) {
              alloutside = false;
              goto zpcheckalloutside;
            }
          }
        }
        zpcheckalloutside:
        if (!alloutside) {
          break;
        } else {
          ++zplayer;
        }
      }
      zplayer -= _Ext;
      if (zplayer > 0) {
        totalremoved += zplayer * block.getNx() * block.getNy();
        block.resize(-zplayer, NbrDirection::ZP);
      }
    }

  }

  std::size_t TotalR{};
  for (const BasicBlock<T, 3> &block : BasicBlocks) {
    TotalR += block.getN();
  }

  // print statistics
  if (!outputinfo) return;
  MPI_RANK(0)
  std::cout << "[BlockGeometryHelper3D<T>::RemoveUnusedCells]: \n" 
  << "  Removed: " << totalremoved << " cells\n"
  << "  Total CellNum: " << Total << " -> " << TotalR << " cells\n";
}

template <typename T>
void BlockGeometryHelper3D<T>::AddVoidCellLayer(const StlReader<T>& reader, bool outputinfo) {
  if (_Ext == 0) return;

  Octree<T>* tree = reader.getTree();
  std::vector<BasicBlock<T, 3>> &BasicBlocks = getAllBasicBlocks();
  if (BasicBlocks.size() == 1) return;
  // build face neighbor infos
  std::vector<std::vector<FaceNbrInfo>> NbrInfos;
  // update block id
  for (std::size_t i = 0; i < BasicBlocks.size(); ++i) BasicBlocks[i].setBlockId(i);
  buildFaceNbrInfos(BasicBlocks, NbrInfos);

  std::size_t Total{};
  for (const BasicBlock<T, 3> &block : BasicBlocks) {
    Total += block.getN();
  }

  // statistics
  std::size_t totaladded{};

  for (BasicBlock<T, 3> &block : BasicBlocks) {
    const std::vector<FaceNbrInfo> &NbrInfo = NbrInfos[block.getBlockId()];

    std::vector<NbrDirection> dirs{NbrDirection::XN, NbrDirection::XP, 
      NbrDirection::YN, NbrDirection::YP, NbrDirection::ZN, NbrDirection::ZP};
    // remove direction that has neighbor
    for (const FaceNbrInfo &info : NbrInfo) {
      dirs.erase(std::remove(dirs.begin(), dirs.end(), info.Direction), dirs.end());
    }
    if (dirs.empty()) continue;

    for (NbrDirection dir : dirs) {
      // 1. XN face, expand along -x direction
      if (dir == NbrDirection::XN) {
        int ix = 0;
        // find if all cells on YZ plane are OUTSIDE
        bool alloutside = true;
        for (int iz = 0; iz < block.getNz(); ++iz) {
          for (int iy = 0; iy < block.getNy(); ++iy) {
            const Vector<int, 3> locidx{ix, iy, iz};
            const Vector<T, 3> vox = block.getVoxel(locidx);
            Octree<T>* node = tree->find(vox);
            if (node != nullptr) {
              if (node->isLeaf() && node->getInside()) {
                alloutside = false;
                goto xncheckalloutside;
              }
            }
          }
        }
        xncheckalloutside:
        if (!alloutside) {
          // has inside cell, expand one layer
          block.resize(1, NbrDirection::XN);
          totaladded += block.getNy() * block.getNz();
        }
      }
      // 2. XP face, expand along +x direction
      if (dir == NbrDirection::XP) {
        int ix = block.getNx() - 1;
        // find if all cells on YZ plane are OUTSIDE
        bool alloutside = true;
        for (int iz = 0; iz < block.getNz(); ++iz) {
          for (int iy = 0; iy < block.getNy(); ++iy) {
            const Vector<int, 3> locidx{ix, iy, iz};
            const Vector<T, 3> vox = block.getVoxel(locidx);
            Octree<T>* node = tree->find(vox);
            if (node != nullptr) {
              if (node->isLeaf() && node->getInside()) {
                alloutside = false;
                goto xpcheckalloutside;
              }
            }
          }
        }
        xpcheckalloutside:
        if (!alloutside) {
          // has inside cell, expand one layer
          block.resize(1, NbrDirection::XP);
          totaladded += block.getNy() * block.getNz();
        }
      }
      // 3. YN face, expand along -y direction
      if (dir == NbrDirection::YN) {
        int iy = 0;
        // find if all cells on XZ plane are OUTSIDE
        bool alloutside = true;
        for (int iz = 0; iz < block.getNz(); ++iz) {
          for (int ix = 0; ix < block.getNx(); ++ix) {
            const Vector<int, 3> locidx{ix, iy, iz};
            const Vector<T, 3> vox = block.getVoxel(locidx);
            Octree<T>* node = tree->find(vox);
            if (node != nullptr) {
              if (node->isLeaf() && node->getInside()) {
                alloutside = false;
                goto yncheckalloutside;
              }
            }
          }
        }
        yncheckalloutside:
        if (!alloutside) {
          // has inside cell, expand one layer
          block.resize(1, NbrDirection::YN);
          totaladded += block.getNx() * block.getNz();
        }
      }
      // 4. YP face, expand along +y direction
      if (dir == NbrDirection::YP) {
        int iy = block.getNy() - 1;
        // find if all cells on XZ plane are OUTSIDE
        bool alloutside = true;
        for (int iz = 0; iz < block.getNz(); ++iz) {
          for (int ix = 0; ix < block.getNx(); ++ix) {
            const Vector<int, 3> locidx{ix, iy, iz};
            const Vector<T, 3> vox = block.getVoxel(locidx);
            Octree<T>* node = tree->find(vox);
            if (node != nullptr) {
              if (node->isLeaf() && node->getInside()) {
                alloutside = false;
                goto ypcheckalloutside;
              }
            }
          }
        }
        ypcheckalloutside:
        if (!alloutside) {
          // has inside cell, expand one layer
          block.resize(1, NbrDirection::YP);
          totaladded += block.getNx() * block.getNz();
        }
      }
      // 5. ZN face, expand along -z direction
      if (dir == NbrDirection::ZN) {
        int iz = 0;
        // find if all cells on XY plane are OUTSIDE
        bool alloutside = true;
        for (int iy = 0; iy < block.getNy(); ++iy) {
          for (int ix = 0; ix < block.getNx(); ++ix) {
            const Vector<int, 3> locidx{ix, iy, iz};
            const Vector<T, 3> vox = block.getVoxel(locidx);
            Octree<T>* node = tree->find(vox);
            if (node != nullptr) {
              if (node->isLeaf() && node->getInside()) {
                alloutside = false;
                goto zncheckalloutside;
              }
            }
          }
        }
        zncheckalloutside:
        if (!alloutside) {
          // has inside cell, expand one layer
          block.resize(1, NbrDirection::ZN);
          totaladded += block.getNx() * block.getNy();
        }
      }
      // 6. ZP face, expand along +z direction
      if (dir == NbrDirection::ZP) {
        int iz = block.getNz() - 1;
        // find if all cells on XY plane are OUTSIDE
        bool alloutside = true;
        for (int iy = 0; iy < block.getNy(); ++iy) {
          for (int ix = 0; ix < block.getNx(); ++ix) {
            const Vector<int, 3> locidx{ix, iy, iz};
            const Vector<T, 3> vox = block.getVoxel(locidx);
            Octree<T>* node = tree->find(vox);
            if (node != nullptr) {
              if (node->isLeaf() && node->getInside()) {
                alloutside = false;
                goto zpcheckalloutside;
              }
            }
          }
        }
        zpcheckalloutside:
        if (!alloutside) {
          // has inside cell, expand one layer
          block.resize(1, NbrDirection::ZP);
          totaladded += block.getNx() * block.getNy();
        }
      }
    }

  }

  std::size_t TotalR{};
  for (const BasicBlock<T, 3> &block : BasicBlocks) {
    TotalR += block.getN();
  }

  // print statistics
  if (!outputinfo) return;
  MPI_RANK(0)
  std::cout << "[BlockGeometryHelper3D<T>::AddVoidCellLayer]: \n" 
  << "  Added: " << totaladded << " cells\n"
  << "  Total CellNum: " << Total << " -> " << TotalR << " cells\n";
}
