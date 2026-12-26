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

// block_geometry2d.hh

#pragma once

#include "geometry/block_geometry2d.h"
// on-demand same-level link enumeration (no global Block2D/Communicator copy)
#include "geometry/block_link_meta.h"
// DirTag / FullTag / AllTag
#include "parallel/comm_plan.h"
// GenericArray / GenericFieldBase constructed by value in the methods below
#include "data_struct/field.h"
// shared coarse->fine stencil enumeration (local + MPI paths)
#include "geometry/intp_stencil.h"
// shared fine->coarse averaging enumeration (local + MPI paths)
#include "geometry/aver_stencil.h"

template <typename T>
Block2D<T>::Block2D(const BasicBlock<T, 2> &baseblock, int olap)
    : BasicBlock<T, 2>(baseblock.getExtBlock(olap)), 
      _BaseBlock(baseblock), _overlap(olap){}


template <typename T>
Block2D<T>::Block2D(const AABB<T, 2> &block, const AABB<int, 2> &idxblock, int blockid,
                    T voxelSize, int olap)
    : BasicBlock<T, 2>(voxelSize, block.getExtended(Vector<T, 2>{voxelSize*olap}),
                       idxblock.getExtended(Vector<int, 2>{olap}), blockid),
      _BaseBlock(voxelSize, block, idxblock, blockid), _overlap(olap) {
  // read from AABBs
  // ReadAABBs(AABBs, AABBflag);
}

template <typename T>
template <typename FieldType, typename LatSet>
void Block2D<T>::SetupBoundary(const AABB<T, 2> &block, FieldType &field,
                               typename FieldType::value_type bdvalue) {
  // temp flag field store the transition flag
  GenericArray<bool> TransFlag(BasicBlock<T, 2>::N, false);
  const int overlap = _overlap;
  for (int y = overlap; y < BasicBlock<T, 2>::Mesh[1] - overlap; ++y) {
    for (int x = overlap; x < BasicBlock<T, 2>::Mesh[0] - overlap; ++x) {
      const Vector<int, 2> locidx{x, y};
      const Vector<T, 2> vox = BasicBlock<T, 2>::getVoxel(locidx);
      for (unsigned int i = 1; i < LatSet::q; ++i) {
        const Vector<T, 2> nvox = vox + latset::c<LatSet>(i) * BasicBlock<T, 2>::VoxelSize;
        if (!block.isInside(nvox)) {
          TransFlag.set(BasicBlock<T, 2>::getIndex(locidx), true);
          break;
        }
      }
    }
  }

  for (std::size_t id = 0; id < BasicBlock<T, 2>::N; ++id) {
    if (TransFlag[id]) field.SetField(id, bdvalue);
  }
}

template <typename T>
template <typename FieldType, typename LatSet>
void Block2D<T>::SetupBoundary(FieldType &field, typename FieldType::value_type fromvalue,
typename FieldType::value_type voidvalue, typename FieldType::value_type bdvalue) {
  // temp flag field store the transition flag
  GenericArray<bool> TransFlag(BasicBlock<T, 2>::N, false);
  const int overlap = _overlap;
  for (int y = overlap; y < BasicBlock<T, 2>::Mesh[1] - overlap; ++y) {
    for (int x = overlap; x < BasicBlock<T, 2>::Mesh[0] - overlap; ++x) {
      const std::size_t idx = x + y * BasicBlock<T, 2>::Mesh[0];
      if (field.get(idx) == fromvalue) {
        for (unsigned int i = 1; i < LatSet::q; ++i) {
          const std::size_t nbridx = idx + latset::c<LatSet>(i) * BasicBlock<T, 2>::Projection;
          if (field.get(nbridx) == voidvalue) {
            TransFlag.set(idx, true);
            break;
          }
        }
      }
    }
  }

  for (std::size_t id = 0; id < BasicBlock<T, 2>::N; ++id) {
    if (TransFlag[id]) field.SetField(id, bdvalue);
  }
}


// -----------blockgeometry2d----------------


template <typename T>
BlockGeometry2D<T>::BlockGeometry2D(int Nx, int Ny, int blocknum, const AABB<T, 2> &block,
                                    T voxelSize, int overlap, int blockXNum, int blockYNum)
    : BasicBlock<T, 2>(voxelSize, block.getExtended(Vector<T, 2>{voxelSize*overlap}),
                       AABB<int, 2>(Vector<int, 2>{0}, Vector<int, 2>{Nx - 1 + 2*overlap, Ny - 1 + 2*overlap})),
      _BaseBlock(voxelSize, block,
                 AABB<int, 2>(Vector<int, 2>{overlap}, Vector<int, 2>{Nx - 1 + overlap, Ny - 1 + overlap})),
      _overlap(overlap), _MaxLevel(std::uint8_t(0)) {
  CreateBlocks(blocknum, blockXNum, blockYNum);
  BuildBlockIndexMap();
  SetupNbrs();
  InitComm();
  PrintInfo();
}

template <typename T>
BlockGeometry2D<T>::BlockGeometry2D(BlockGeometryHelper2D<T> &GeoHelper)
    : BasicBlock<T, 2>(GeoHelper), _BaseBlock(GeoHelper.getBaseBlock()), 
      _overlap(GeoHelper.getOverlap()), _MaxLevel(GeoHelper.getMaxLevel()) {
  // The rank-local pointer table is derived state built by LoadBalancing().
  if (!GeoHelper.getAllBasicBlocks().empty() &&
      GeoHelper.getAllBlockIndexPtrs().empty()) {
    std::cerr << "[BlockGeometry2D]: call LoadBalancing() after the block "
                 "decomposition before constructing the geometry"
              << std::endl;
    exit(1);
  }
  // create blocks from GeoHelper; same overlap rule as Init(), so a rebuild
  // does not shift the ghost-cell indices
  for (BasicBlock<T, 2> *baseblock : GeoHelper.getBasicBlocks()) {
    _Blocks.emplace_back(*baseblock, _overlap);
  }
  BuildBlockIndexMap();
  SetupNbrs();
  InitAllComm();
#ifdef MPI_ENABLED
  InitAllMPIComm(GeoHelper);
#endif
  PrintInfo();
}

template <typename T>
BlockGeometry2D<T>::BlockGeometry2D(const BlockReader<T,2>& blockreader, bool useReaderOlap) 
    : BasicBlock<T, 2>(blockreader.getBasicBlock()), _BaseBlock(blockreader.getBaseBlock()), 
      _overlap(1), _MaxLevel(blockreader.getMaxLevel()) {
  // create blocks from Block Reader
  int iblock{};
  for (const BasicBlock<T, 2> &baseblock : blockreader.getBlocks()) {
    int overlap{};
    if (useReaderOlap) {
      overlap = blockreader.getOverlaps()[iblock];
    } else {
      overlap = (baseblock.getLevel() != std::uint8_t(0)) ? 2 : 1;
    }
    _Blocks.emplace_back(baseblock, overlap);
    ++iblock;
  }
  BuildBlockIndexMap();
  SetupNbrs();
  InitAllComm();
  PrintInfo();
}

template <typename T>
void BlockGeometry2D<T>::PrintInfo() const {
  std::size_t cellnum = getTotalCellNum();
  // DO NOT use MPI_RANK(0) before getTotalCellNum() cause we have: mpi().barrier();
  MPI_RANK(0)
  std::cout << "[BlockGeometry2D]: "
            << "Total Cell Num: " << cellnum << std::endl;
#ifndef MPI_ENABLED
  std::cout << "BlockNum: " << _Blocks.size() << " with StdDev: "
            << ComputeBlockNStdDev(_BasicBlocks) << std::endl;
#endif
}

template <typename T>
void BlockGeometry2D<T>::Init(BlockGeometryHelper2D<T> &GeoHelper) {
  // The rank-local pointer table is derived state built by LoadBalancing(); a
  // rebuild from an empty table would silently create no blocks.
  if (!GeoHelper.getAllBasicBlocks().empty() &&
      GeoHelper.getAllBlockIndexPtrs().empty()) {
    std::cerr << "[BlockGeometry2D]: call LoadBalancing() after the block "
                 "decomposition before rebuilding the geometry"
              << std::endl;
    exit(1);
  }
  ;
  _Blocks.clear();
  // Create blocks from GeoHelper; overlap comes from the helper, not the
  // refinement level, so ghost-cell indices stay consistent after a rebuild.
  for (BasicBlock<T, 2> *baseblock : GeoHelper.getBasicBlocks()) {
    int overlap = _overlap;
    _Blocks.emplace_back(*baseblock, overlap);
  }
  BuildBlockIndexMap();
  SetupNbrs();
  InitAllComm();
#ifdef MPI_ENABLED
  InitAllMPIComm(GeoHelper);
#endif
  // New blocks and communicators: plans built against the old set are stale.
  ++_geometryGeneration;
  PrintInfo();
}

template <typename T>
template <typename FieldType>
void BlockGeometry2D<T>::InitVoxelMap(FieldType& FieldM, std::uint8_t voidflag) {
  #ifdef _VOX_ENABLED
  ++_geometryGeneration;
  std::size_t TotalRemoved{};
  std::size_t TotalSharedPairs{};
  std::size_t TotalMpiCells{};
  std::size_t TotalvoxNum{};
  std::size_t TotalOwnedNum{};
  int iblock{};
  for (Block2D<T>& block : _Blocks) {
    auto& field = FieldM.getBlockField(iblock).getFieldType().getField(0);
    // A same-level shared link packs Scell, Rcell: the even slot indexes the
    // SEND block (comm.SendBlockId), the odd slot this block.  Testing the send
    // slot against this block's field prunes live pairs whenever the two masks
    // disagree at the same local index.
    auto peerField = [&](const SharedComm& comm) -> decltype(auto) {
      if (!hasBlock(comm.SendBlockId)) {
        std::cerr << "[BlockGeometry2D<T>::InitVoxelMap]: send block "
                  << comm.SendBlockId << " of block " << block.getBlockId()
                  << " is not in this geometry" << std::endl;
        exit(1);
      }
      return FieldM
        .getBlockField(static_cast<int>(findBlockIndex(comm.SendBlockId)))
        .getFieldType()
        .getField(0);
    };
    std::size_t N = block.getN();
    const BasicBlock<T, 2>& base = block.getBaseBlock();
    const Vector<int, 2> baseMesh = base.getMesh();
    const int overlap = block.getOverlap();
    std::vector<std::size_t> vox_to_aabb;
    vox_to_aabb.reserve(N);
    for (std::size_t id = 0; id < N; ++id) {
      if (field[id] != voidflag) vox_to_aabb.emplace_back(id);
    }
    const std::size_t voxNum = vox_to_aabb.size();
    TotalvoxNum += voxNum;
    block.getVoxelMap().Init(N, voxNum);
    for (std::size_t idx = 0; idx < voxNum; ++idx) {
      const std::size_t id = vox_to_aabb[idx];
      const Vector<int, 2> loc = block.getLoc(id);
      const bool owned =
        loc[0] >= overlap && loc[0] < overlap + baseMesh[0] &&
        loc[1] >= overlap && loc[1] < overlap + baseMesh[1];
      const bool edge =
        owned && (loc[0] - overlap < overlap ||
                  loc[0] >= overlap + baseMesh[0] - overlap ||
                  loc[1] - overlap < overlap ||
                  loc[1] >= overlap + baseMesh[1] - overlap);
      block.getVoxelMap().setSlot(idx, id, owned, edge);
    }
    TotalOwnedNum += block.getVoxelMap().getOwnedNum();

    // remove void cells from communicator
    Communicator& COMM = block.getCommunicator();
    auto pruneSharedPairs = [&](std::vector<SharedComm>& comms) {
      for (SharedComm& comm : comms) {
        // because indices are ordered as: Scell0, Rcell0; Scell1, Rcell1, ...
        // use iterator seems complex, we create a new vector instead
        const auto& sendField = peerField(comm);
        std::vector<std::size_t> newSendRecvs;
        newSendRecvs.reserve(comm.SendRecvCells.size());
        for (std::size_t i = 0; i < comm.SendRecvCells.size(); i += 2) {
          if (sendField[comm.SendRecvCells[i]] != voidflag &&
              field[comm.SendRecvCells[i+1]] != voidflag) {
            newSendRecvs.emplace_back(comm.SendRecvCells[i]);
            newSendRecvs.emplace_back(comm.SendRecvCells[i+1]);
          }
        }
        if (newSendRecvs.size() != comm.SendRecvCells.size()) {
          const std::size_t removed =
            (comm.SendRecvCells.size() - newSendRecvs.size()) / 2;
          TotalRemoved += removed;
          TotalSharedPairs += removed;
          comm.SendRecvCells = newSendRecvs;
          comm.SendRecvCells.shrink_to_fit();
        }
      }
    };
    pruneSharedPairs(COMM.Comm.Comms);
    pruneSharedPairs(COMM.AllComm.Comms);

    #ifdef MPI_ENABLED

    auto pruneMpiCells = [&](std::vector<DistributedComm>& comms) {
      for (DistributedComm& comm : comms) {
        std::vector<std::size_t> newcells;
        newcells.reserve(comm.Cells.size());
        for (std::size_t id : comm.Cells) {
          if (field[id] != voidflag) newcells.emplace_back(id);
        }
        if (newcells.size() != comm.Cells.size()) {
          const std::size_t removed = comm.Cells.size() - newcells.size();
          TotalRemoved += removed;
          TotalMpiCells += removed;
          comm.Cells = newcells;
          comm.Cells.shrink_to_fit();
        }
      }
    };
    pruneMpiCells(COMM.MPIComm.Recvs);
    pruneMpiCells(COMM.MPIComm.Sends);
    pruneMpiCells(COMM.AllMPIComm.Recvs);
    pruneMpiCells(COMM.AllMPIComm.Sends);
    pruneMpiCells(COMM.DirRecvs);
    pruneMpiCells(COMM.DirSends);

    #endif

    ++iblock;
  }

  #ifdef MPI_ENABLED
		mpi().reduceAndBcast(TotalRemoved, MPI_SUM);
    mpi().reduceAndBcast(TotalvoxNum, MPI_SUM);
    mpi().reduceAndBcast(TotalOwnedNum, MPI_SUM);
  #endif
#ifdef MPI_ENABLED
  mpi().reduceAndBcast(TotalSharedPairs, MPI_SUM);
  mpi().reduceAndBcast(TotalMpiCells, MPI_SUM);
#endif
  _lastPrunedSharedPairs = TotalSharedPairs;
  _lastPrunedMpiCells = TotalMpiCells;

  MPI_RANK(0)
  std::cout << "[BlockGeometry::InitVoxelMap]:\n"
            << "  Active voxel number: " << TotalvoxNum << "\n"
            << "  Owned voxel number:  " << TotalOwnedNum << "\n"
            << "  Removed: " << TotalRemoved << " entries in Communicator ("
            << TotalSharedPairs << " shared cell pairs, "
            << TotalMpiCells << " MPI cells)" << std::endl;

  #endif
}


template <typename T>
template <typename FieldType>
std::size_t BlockGeometry2D<T>::getTotalActiveCellNum(const FieldType& FieldM,
                                                      std::uint8_t voidflag) const {
  std::size_t sum{};
  for (std::size_t iblock = 0; iblock < _Blocks.size(); ++iblock) {
    const auto& field =
      FieldM.getBlockField(static_cast<int>(iblock)).getField(0);
    for (std::size_t id = 0; id < field.size(); ++id) {
      if (field[id] != voidflag) ++sum;
    }
  }
#ifdef MPI_ENABLED
  std::size_t result{};
  mpi().barrier();
  mpi().reduce(sum, result, MPI_SUM);
  return result;
#else
  return sum;
#endif
}

template <typename T>
template <typename FieldType>
std::size_t BlockGeometry2D<T>::getTotalOwnedCellNum(const FieldType& FieldM,
                                                     std::uint8_t voidflag) const {
  std::size_t sum{};
  for (std::size_t iblock = 0; iblock < _Blocks.size(); ++iblock) {
    const auto& field =
      FieldM.getBlockField(static_cast<int>(iblock)).getField(0);
    const Block2D<T>& block = _Blocks[iblock];
    const Vector<int, 2> mesh = block.getBaseBlock().getMesh();
    const int overlap = block.getOverlap();
    for (int y = 0; y < mesh[1]; ++y) {
      for (int x = 0; x < mesh[0]; ++x) {
        const std::size_t id =
          block.getIndex(Vector<int, 2>{x + overlap, y + overlap});
        if (field[id] != voidflag) ++sum;
      }
    }
  }
#ifdef MPI_ENABLED
  std::size_t result{};
  mpi().barrier();
  mpi().reduce(sum, result, MPI_SUM);
  return result;
#else
  return sum;
#endif
}

template <typename T>
template <typename FieldType>
double BlockGeometry2D<T>::getFillRatio(const FieldType& FieldM,
                                        std::uint8_t voidflag) const {
  const std::size_t allocated = getTotalCellNum();
  if (allocated == 0) return 0.;
  return static_cast<double>(getTotalActiveCellNum(FieldM, voidflag)) /
         static_cast<double>(allocated);
}

template <typename T>
template <typename FieldType>
double BlockGeometry2D<T>::getOwnedFillRatio(const FieldType& FieldM,
                                             std::uint8_t voidflag) const {
  const std::size_t allocated = getTotalCellNum();
  if (allocated == 0) return 0.;
  return static_cast<double>(getTotalOwnedCellNum(FieldM, voidflag)) /
         static_cast<double>(allocated);
}

template <typename T>
template <typename FieldType>
void BlockGeometry2D<T>::PrintFillRatio(const FieldType& FieldM,
                                        std::uint8_t voidflag) const {
  std::size_t localActive{};
  std::size_t localAllocated{};
  double localMin{1.};
  double localMax{};
  for (std::size_t iblock = 0; iblock < _Blocks.size(); ++iblock) {
    const auto& field =
      FieldM.getBlockField(static_cast<int>(iblock)).getField(0);
    std::size_t active{};
    for (std::size_t id = 0; id < field.size(); ++id) {
      if (field[id] != voidflag) ++active;
    }
    const std::size_t allocated = _Blocks[iblock].getN();
    localActive += active;
    localAllocated += allocated;
    if (allocated > 0) {
      const double f = static_cast<double>(active) / static_cast<double>(allocated);
      localMin = std::min(localMin, f);
      localMax = std::max(localMax, f);
    }
  }
  const std::size_t active = getTotalActiveCellNum(FieldM, voidflag);
  const std::size_t owned = getTotalOwnedCellNum(FieldM, voidflag);
  const std::size_t allocated = getTotalCellNum();
  const double fill = allocated ? static_cast<double>(active) / allocated : 0.;
  const double ownedFill =
    allocated ? static_cast<double>(owned) / allocated : 0.;
  const double localAvg =
    localAllocated ? static_cast<double>(localActive) / localAllocated : 0.;
  MPI_RANK(0)
  std::cout << "[BlockGeometry2D::PrintFillRatio]:\n"
            << "  Allocated cells (block-local, halo included): " << allocated << "\n"
            << "  Active cells    (block-local, halo included): " << active << "\n"
            << "  Owned cells     (unique across blocks):      " << owned << "\n"
            << "  Active fill ratio: " << fill << "\n"
            << "  Owned fill ratio:  " << ownedFill << "\n"
            << "  Block active fill (local): min " << localMin << ", avg " << localAvg
            << ", max " << localMax << std::endl;
}

template <typename T>
std::size_t BlockGeometry2D<T>::getTotalCellNum() const {
  std::size_t sum{};
  for (const Block2D<T> &block : _Blocks) sum += block.getN();
#ifdef MPI_ENABLED
  std::size_t Result{};
  mpi().barrier();
	mpi().reduce(sum, Result, MPI_SUM);
  return Result;
#else
  return sum;
#endif
}

template <typename T>
std::size_t BlockGeometry2D<T>::getBaseCellNum() const {
  std::size_t sum{};
  for (const Block2D<T> &block : _Blocks) sum += block.getBaseBlock().getN();
#ifdef MPI_ENABLED
  std::size_t Result{};
  mpi().barrier();
	mpi().reduce(sum, Result, MPI_SUM);
  return Result;
#else
  return sum;
#endif
}

template <typename T>
std::size_t BlockGeometry2D<T>::getOwnedCellNum() const {
  std::size_t sum{};
  for (const Block2D<T> &block : _Blocks) {
#ifdef _VOX_ENABLED
    const VoxelMap &map = block.getVoxelMap();
    if (map.isInitialized()) {
      sum += map.getOwnedNum();
      continue;
    }
#endif
    sum += block.getBaseBlock().getN();
  }
#ifdef MPI_ENABLED
  mpi().reduceAndBcast(sum, MPI_SUM);
#endif
  return sum;
}

template <typename T>
void BlockGeometry2D<T>::DivideBlocks(int blocknum, int blockXNum, int blockYNum) {
  _BlockAABBs.clear();
  _BlockAABBs.reserve(blocknum);
  if (blockXNum == 0 || blockYNum == 0) {
    // default scheme
    DivideBlock2D(_BaseBlock, blocknum, _BlockAABBs);
  } else {
    // manually divide
    DivideBlock2D(_BaseBlock, blockXNum, blockYNum, _BlockAABBs);
  }
}

template <typename T>
void BlockGeometry2D<T>::CreateBlocks(int blocknum, int blockXNum, int blockYNum) {
  DivideBlocks(blocknum, blockXNum, blockYNum);

  _Blocks.clear();
  _Blocks.reserve(_BlockAABBs.size());
  _BasicBlocks.clear();
  _BasicBlocks.reserve(_BlockAABBs.size());
  // create blocks
  int blockid = 0;
  const T voxsize = _BaseBlock.getVoxelSize();
  for (const AABB<int, 2> &blockaabb : _BlockAABBs) {
    Vector<T, 2> MIN =
      (blockaabb.getMin() - Vector<int,2>{_overlap}) * voxsize + _BaseBlock.getMin();
    Vector<T, 2> MAX =
      (blockaabb.getMax() - Vector<int,2>{_overlap-1}) * voxsize + _BaseBlock.getMin();
    AABB<T, 2> aabb(MIN, MAX);
    _Blocks.emplace_back(aabb, blockaabb, blockid, voxsize, _overlap);
    _BasicBlocks.emplace_back(voxsize, aabb, blockaabb, blockid);
    blockid++;
  }
  // The block set was replaced; plans built against the old one are stale.
  ++_geometryGeneration;
}

template <typename T>
void BlockGeometry2D<T>::SetupNbrs() {
  for (Block2D<T> &block : _Blocks) {
    int id = block.getBlockId();
    std::vector<Block2D<T> *> &nbrsvec = block.getNeighbors();
    nbrsvec.clear();
    for (Block2D<T> &blockn : _Blocks) {
      int idn = blockn.getBlockId();
      if (id != idn) {
        if (isOverlapped(block.getBaseBlock().getExtBlock(block.getOverlap()),
                         blockn.getBaseBlock())) {
          nbrsvec.push_back(&blockn);
        }
      }
    }
  }
}

// communication setup, decomposition and helper implementations follow
#include "geometry/block_geometry2d_comm.hh"
#include "geometry/block_geometry2d_decomp.hh"
#include "geometry/block_geometry2d_helper.hh"
