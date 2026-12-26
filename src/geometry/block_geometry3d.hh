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

// block_geometry3d.hh

#pragma once

#include <iomanip>
#include <algorithm>
#include <limits>

#include "geometry/block_geometry3d.h"
// on-demand same-level link enumeration (no global Block3D/Communicator copy)
#include "geometry/block_link_meta.h"
// DirTag / FullTag / AllTag
#include "parallel/comm_plan.h"
// shared coarse->fine stencil enumeration (local + MPI paths)
#include "geometry/intp_stencil.h"
// shared fine->coarse averaging enumeration (local + MPI paths)
#include "geometry/aver_stencil.h"
// domain-sized geometry record used as a decomposition input
#include "geometry/voxel_geometry.h"

template <typename T>
void GeometryFlagField<T>::Init(const flbgeo::VoxelGeometry<T>& geo,
                                std::uint8_t domainflag, std::uint8_t voidflag) {
  _Nx = geo.getNx();
  _Ny = geo.getNy();
  _Nz = geo.getNz();
  _NxNy = _Nx * _Ny;
  // A domain-sized record has no STL bounding-box padding: the record's own
  // first cell is the first index, so RemoveUnusedCells may trim to the active
  // bounding box.
  _Ext = 0;
  _Shift = _NxNy + _Nx + 1;
  _VoxelSize = geo.getVoxelSize();
  // operator[] rounds (pos - _MinVoxel) / _VoxelSize, so index (0,0,0) must be
  // the centre of the record's first cell; otherwise every lookup is off by
  // one cell and the split statistics silently sample the wrong cells.
  _MinVoxel = geo.getDomain().getMin() +
              Vector<T, 3>{T(0.5) * _VoxelSize, T(0.5) * _VoxelSize,
                           T(0.5) * _VoxelSize};
  _VoidFlag = voidflag;
  if (_FlagField) delete[] _FlagField;
  const std::size_t size = static_cast<std::size_t>(_Nx + 2) *
                           static_cast<std::size_t>(_Ny + 2) *
                           static_cast<std::size_t>(_Nz + 2);
  _FlagField = new std::uint8_t[size];
  std::fill(_FlagField, _FlagField + size, voidflag);
  for (int z = 0; z < _Nz; ++z) {
    for (int y = 0; y < _Ny; ++y) {
      for (int x = 0; x < _Nx; ++x) {
        const std::size_t id = geo.getIndex(Vector<int, 3>{x, y, z});
        set(x, y, z, geo.isDomain(id) ? domainflag : voidflag);
      }
    }
  }
}

template <typename T>
Block3D<T>::Block3D(const BasicBlock<T, 3> &baseblock, int olap)
    : BasicBlock<T, 3>(baseblock.getExtBlock(olap)), 
    _BaseBlock(baseblock), _overlap(olap) {}


template <typename T>
Block3D<T>::Block3D(const AABB<T, 3> &block, const AABB<int, 3> &idxblock, int blockid,
                    T voxelSize, int olap)
    : BasicBlock<T, 3>(voxelSize, block.getExtended(Vector<T, 3>{voxelSize*olap}),
                       idxblock.getExtended(Vector<int, 3>{olap}), blockid),
      _BaseBlock(voxelSize, block, idxblock, blockid), _overlap(olap) {
  // read from AABBs
  // ReadAABBs(AABBs, AABBflag);
}

template <typename T>
template <typename FieldType, typename LatSet>
void Block3D<T>::CleanLonelyFlags(FieldType& field, std::uint8_t flag, std::uint8_t voidflag, 
  unsigned int lonelyth, bool& cleaned, std::size_t& count) {
  GenericArray<bool> TransFlag(BasicBlock<T, 3>::N, false);
  const int overlap = _overlap;
  for (int z = overlap; z < BasicBlock<T, 3>::Mesh[2] - overlap; ++z) {
    for (int y = overlap; y < BasicBlock<T, 3>::Mesh[1] - overlap; ++y) {
      std::size_t id = BasicBlock<T, 3>::getIndex(Vector<int, 3>{overlap, y, z});
      for (int x = overlap; x < BasicBlock<T, 3>::Mesh[0] - overlap; ++x) {
        if (util::isFlag(field.get(id), flag)) {
          unsigned int lonely{};
          for (unsigned int i = 1; i < LatSet::q; ++i) {
            // get neighbor cell index
            const std::size_t nbridx = id + latset::c<LatSet>(i) * BasicBlock<T, 3>::getProjection();
            if (util::isFlag(field.get(nbridx), flag)) ++lonely;
          }
          if (lonely < lonelyth) {
            TransFlag[id] = true;
            cleaned = true;
            ++count;
          }
        }
        ++id;
      }
    }
  }
  
  if (cleaned) {
    for (std::size_t id = 0; id < BasicBlock<T, 3>::N; ++id) {
      if (TransFlag[id]) field.SetField(id, voidflag);
    }
  }
}

template <typename T>
template <typename FieldType, typename LatSet>
void Block3D<T>::SetupBoundary(const AABB<T, 3> &block, FieldType &field,
                               typename FieldType::value_type bdvalue) {
  // temp flag field store the transition flag
  GenericArray<bool> TransFlag(BasicBlock<T, 3>::N, false);
  const int overlap = _overlap;
  for (int z = overlap; z < BasicBlock<T, 3>::Mesh[2] - overlap; ++z) {
    for (int y = overlap; y < BasicBlock<T, 3>::Mesh[1] - overlap; ++y) {
      for (int x = overlap; x < BasicBlock<T, 3>::Mesh[0] - overlap; ++x) {
        const Vector<int, 3> locidx{x, y, z};
        const Vector<T, 3> vox = BasicBlock<T, 3>::getVoxel(locidx);
        for (unsigned int i = 1; i < LatSet::q; ++i) {
          const Vector<T, 3> nvox = vox + latset::c<LatSet>(i) * BasicBlock<T, 3>::VoxelSize;
          if (!block.isInside(nvox)) {
            TransFlag.set(BasicBlock<T, 3>::getIndex(locidx), true);
            break;
          }
        }
      }
    }
  }

  for (std::size_t id = 0; id < BasicBlock<T, 3>::N; ++id) {
    if (TransFlag[id]) field.SetField(id, bdvalue);
  }
}

template <typename T>
template <typename FieldType, typename LatSet>
void Block3D<T>::SetupBoundary(FieldType &field, typename FieldType::value_type fromvalue,
typename FieldType::value_type voidvalue, typename FieldType::value_type bdvalue) {
  // temp flag field store the transition flag
  GenericArray<bool> TransFlag(BasicBlock<T, 3>::N, false);
  const int overlap = _overlap;
  for (int z = overlap; z < BasicBlock<T, 3>::Mesh[2] - overlap; ++z) {
    for (int y = overlap; y < BasicBlock<T, 3>::Mesh[1] - overlap; ++y) {
      for (int x = overlap; x < BasicBlock<T, 3>::Mesh[0] - overlap; ++x) {
        const std::size_t idx = x + y * BasicBlock<T, 3>::Projection[1] + z * BasicBlock<T, 3>::Projection[2];
        if (field.get(idx) == fromvalue) {
          for (unsigned int i = 1; i < LatSet::q; ++i) {
            const std::size_t nbridx = idx + latset::c<LatSet>(i) * BasicBlock<T, 3>::Projection;
            if (field.get(nbridx) == voidvalue) {
              TransFlag.set(idx, true);
              break;
            }
          }
        }
      }
    }
  }

  for (std::size_t id = 0; id < BasicBlock<T, 3>::N; ++id) {
    if (TransFlag[id]) field.SetField(id, bdvalue);
  }
}

template <typename T>
template <typename FieldType>
void Block3D<T>::ReadOctree(Octree<T>* tree, FieldType& field, typename FieldType::value_type stlflag) {
  for (int z = 0; z < BasicBlock<T, 3>::Mesh[2]; ++z) {
    for (int y = 0; y < BasicBlock<T, 3>::Mesh[1]; ++y) {
      for (int x = 0; x < BasicBlock<T, 3>::Mesh[0]; ++x) {
        const Vector<int, 3> locidx{x, y, z};
        const Vector<T, 3> vox = BasicBlock<T, 3>::getVoxel(locidx);
        // get the node containing the voxel
        Octree<T>* node = tree->find(vox);
        if (node != nullptr) {
          // check if it is a [leaf] node and if it is [inside]
          if (node->isLeaf() && node->getInside())
            field.SetField(BasicBlock<T, 3>::getIndex(locidx), stlflag);
        }
      }
    }
  }
}

// -----------blockgeometry3d----------------


template <typename T>
BlockGeometry3D<T>::BlockGeometry3D(int Nx, int Ny, int Nz, int blocknum,
                                    const AABB<T, 3> &block, T voxelSize, int overlap,
                                    int blockXNum, int blockYNum, int blockZNum)
    : BasicBlock<T, 3>(
        voxelSize, block.getExtended(Vector<T, 3>{voxelSize*overlap}),
        AABB<int, 3>(Vector<int, 3>{0}, Vector<int, 3>{Nx - 1 + 2*overlap, Ny - 1 + 2*overlap, Nz - 1 + 2*overlap})),
      _BaseBlock(voxelSize, block,
                 AABB<int, 3>(Vector<int, 3>{overlap}, Vector<int, 3>{Nx - 1 + overlap, Ny - 1 + overlap, Nz - 1 + overlap})),
      _overlap(overlap), _MaxLevel(std::uint8_t(0)) {
  CreateBlocks(blocknum, blockXNum, blockYNum, blockZNum);
  BuildBlockIndexMap();
  SetupNbrs();
  InitComm();
  PrintInfo();
}

template <typename T>
BlockGeometry3D<T>::BlockGeometry3D(BlockGeometryHelper3D<T> &GeoHelper)
    : BasicBlock<T, 3>(GeoHelper), _BaseBlock(GeoHelper.getBaseBlock()), 
      _overlap(GeoHelper.getOverlap()), _MaxLevel(GeoHelper.getMaxLevel()) {
  // The rank-local pointer table is derived state built by LoadBalancing().
  // A decomposition that only replaces getAllBasicBlocks() leaves it empty;
  // fail loudly instead of iterating an empty/stale table.
  if (!GeoHelper.getAllBasicBlocks().empty() &&
      GeoHelper.getAllBlockIndexPtrs().empty()) {
    std::cerr << "[BlockGeometry3D]: call LoadBalancing() after the block "
                 "decomposition before constructing the geometry"
              << std::endl;
    exit(1);
  }
  // create blocks from GeoHelper; same overlap rule as Init(), so a rebuild
  // does not shift the ghost-cell indices
  for (BasicBlock<T, 3> *baseblock : GeoHelper.getBasicBlocks()) {
    _Blocks.emplace_back(*baseblock, _overlap);
    _BasicBlocks.emplace_back(*baseblock);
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
BlockGeometry3D<T>::BlockGeometry3D(const BlockReader<T,3>& blockreader, bool useReaderOlap) 
    : BasicBlock<T, 3>(blockreader.getBasicBlock()), _BaseBlock(blockreader.getBaseBlock()), 
      _overlap(1), _MaxLevel(blockreader.getMaxLevel()) {
  // create blocks from Block Reader
  int iblock{};
  for (const BasicBlock<T, 3> &baseblock : blockreader.getBlocks()) {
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
BlockGeometry3D<T>::BlockGeometry3D(const StlReader<T>& reader, int blocknum) 
    : BasicBlock<T, 3>(reader.getVoxelSize(), 
        AABB<T, 3>(reader.getMesh().getMin() - reader.getVoxelSize(), reader.getMesh().getMax() + reader.getVoxelSize()),
        AABB<int, 3>(Vector<int, 3>{0}, 
                     Vector<int, 3>{int(std::ceil(reader.getMesh().getMax_Min()[0] / reader.getVoxelSize())) + 1, 
                                    int(std::ceil(reader.getMesh().getMax_Min()[1] / reader.getVoxelSize())) + 1,
                                    int(std::ceil(reader.getMesh().getMax_Min()[2] / reader.getVoxelSize())) + 1})),
      _BaseBlock(reader.getVoxelSize(), 
        AABB<T, 3>(reader.getMesh().getMin(), reader.getMesh().getMax()),
        AABB<int, 3>(Vector<int, 3>{1}, 
                     Vector<int, 3>{int(std::ceil(reader.getMesh().getMax_Min()[0] / reader.getVoxelSize())), 
                                    int(std::ceil(reader.getMesh().getMax_Min()[1] / reader.getVoxelSize())),
                                    int(std::ceil(reader.getMesh().getMax_Min()[2] / reader.getVoxelSize()))})), 
      _overlap(1), _MaxLevel(std::uint8_t(0)) {
  CreateBlocks(blocknum);
  BuildBlockIndexMap();
  SetupNbrs();
  InitComm();
  PrintInfo();
}

template <typename T>
void BlockGeometry3D<T>::PrintInfo() const {
  std::size_t total_cellnum = getTotalCellNum();
  std::size_t base_cellnum = getBaseCellNum();
  // DO NOT use MPI_RANK(0) before getTotalCellNum() cause we have: mpi().barrier();
  MPI_RANK(0)
  std::cout << "[BlockGeometry3D]:\n" 
            << "  Total CellNum: " << total_cellnum << " \n"
            << "  Base CellNum: " << base_cellnum << std::endl;
#ifndef MPI_ENABLED
  std::cout << "  BlockNum: " << _Blocks.size() << " with StdDev: "
            << ComputeBlockNStdDev(_BasicBlocks) << std::endl;
#endif
}

template <typename T>
void BlockGeometry3D<T>::Init(BlockGeometryHelper3D<T> &GeoHelper) {
  // The rank-local pointer table is derived state built by LoadBalancing(); a
  // rebuild from an empty table would silently create no blocks.
  if (!GeoHelper.getAllBasicBlocks().empty() &&
      GeoHelper.getAllBlockIndexPtrs().empty()) {
    std::cerr << "[BlockGeometry3D]: call LoadBalancing() after the block "
                 "decomposition before rebuilding the geometry"
              << std::endl;
    exit(1);
  }
  ;
  _Blocks.clear();
  _BasicBlocks.clear();
  // create blocks from GeoHelper.  Overlap comes from the helper, not from the
  // refinement level: the constructor and Init must use the same rule, or a
  // rebuild shifts every ghost-cell index.
  for (BasicBlock<T, 3> *baseblock : GeoHelper.getBasicBlocks()) {
    int overlap = _overlap;
    _Blocks.emplace_back(*baseblock, overlap);
    _BasicBlocks.emplace_back(*baseblock);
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
void BlockGeometry3D<T>::InitVoxelMap(FieldType& FieldM, std::uint8_t voidflag) {
  #ifdef _VOX_ENABLED
  ++_geometryGeneration;
  std::size_t TotalRemoved{};
  std::size_t TotalSharedPairs{};
  std::size_t TotalMpiCells{};
  std::size_t TotalvoxNum{};
  std::size_t TotalOwnedNum{};
  int iblock{};
  for (Block3D<T>& block : _Blocks) {
    auto& field = FieldM.getBlockField(iblock).getFieldType().getField(0);
    // A same-level shared link packs Scell, Rcell: the even slot indexes the
    // SEND block (comm.SendBlockId), the odd slot this block.  Testing the send
    // slot against this block's field prunes live pairs whenever the two masks
    // disagree at the same local index.
    auto peerField = [&](const SharedComm& comm) -> decltype(auto) {
      if (!hasBlock(comm.SendBlockId)) {
        std::cerr << "[BlockGeometry3D<T>::InitVoxelMap]: send block "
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
    const BasicBlock<T, 3>& base = block.getBaseBlock();
    const Vector<int, 3> baseMesh = base.getMesh();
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
      const Vector<int, 3> loc = block.getLoc(id);
      const bool owned =
        loc[0] >= overlap && loc[0] < overlap + baseMesh[0] &&
        loc[1] >= overlap && loc[1] < overlap + baseMesh[1] &&
        loc[2] >= overlap && loc[2] < overlap + baseMesh[2];
      const bool edge =
        owned && (loc[0] - overlap < overlap ||
                  loc[0] >= overlap + baseMesh[0] - overlap ||
                  loc[1] - overlap < overlap ||
                  loc[1] >= overlap + baseMesh[1] - overlap ||
                  loc[2] - overlap < overlap ||
                  loc[2] >= overlap + baseMesh[2] - overlap);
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
std::size_t BlockGeometry3D<T>::getTotalActiveCellNum(const FieldType& FieldM,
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
  mpi().reduceAndBcast(sum, MPI_SUM);
  return sum;
#else
  return sum;
#endif
}

template <typename T>
template <typename FieldType>
std::size_t BlockGeometry3D<T>::getTotalOwnedCellNum(const FieldType& FieldM,
                                                     std::uint8_t voidflag) const {
  std::size_t sum{};
  for (std::size_t iblock = 0; iblock < _Blocks.size(); ++iblock) {
    const auto& field =
      FieldM.getBlockField(static_cast<int>(iblock)).getField(0);
    const Block3D<T>& block = _Blocks[iblock];
    const Vector<int, 3> mesh = block.getBaseBlock().getMesh();
    const int overlap = block.getOverlap();
    for (int z = 0; z < mesh[2]; ++z) {
      for (int y = 0; y < mesh[1]; ++y) {
        for (int x = 0; x < mesh[0]; ++x) {
          const std::size_t id =
            block.getIndex(Vector<int, 3>{x + overlap, y + overlap, z + overlap});
          if (field[id] != voidflag) ++sum;
        }
      }
    }
  }
#ifdef MPI_ENABLED
  mpi().reduceAndBcast(sum, MPI_SUM);
  return sum;
#else
  return sum;
#endif
}

template <typename T>
template <typename FieldType>
double BlockGeometry3D<T>::getFillRatio(const FieldType& FieldM,
                                        std::uint8_t voidflag) const {
  const std::size_t allocated = getTotalCellNum();
  if (allocated == 0) return 0.;
  return static_cast<double>(getTotalActiveCellNum(FieldM, voidflag)) /
         static_cast<double>(allocated);
}

template <typename T>
template <typename FieldType>
double BlockGeometry3D<T>::getOwnedFillRatio(const FieldType& FieldM,
                                             std::uint8_t voidflag) const {
  const std::size_t allocated = getTotalCellNum();
  if (allocated == 0) return 0.;
  return static_cast<double>(getTotalOwnedCellNum(FieldM, voidflag)) /
         static_cast<double>(allocated);
}

template <typename T>
template <typename FieldType>
void BlockGeometry3D<T>::PrintFillRatio(const FieldType& FieldM,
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
  std::cout << "[BlockGeometry3D::PrintFillRatio]:\n"
            << "  Allocated cells (block-local, halo included): " << allocated << "\n"
            << "  Active cells    (block-local, halo included): " << active << "\n"
            << "  Owned cells     (unique across blocks):      " << owned << "\n"
            << "  Active fill ratio: " << fill << "\n"
            << "  Owned fill ratio:  " << ownedFill << "\n"
            << "  Block active fill (local): min " << localMin << ", avg " << localAvg
            << ", max " << localMax << std::endl;
}

template <typename T>
std::size_t BlockGeometry3D<T>::getTotalCellNum() const {
  std::size_t sum{};
  for (const Block3D<T> &block : _Blocks) sum += block.getN();
#ifdef MPI_ENABLED
  mpi().reduceAndBcast(sum, MPI_SUM);
  return sum;
#else
  return sum;
#endif
}

template <typename T>
std::size_t BlockGeometry3D<T>::getBaseCellNum() const {
  std::size_t sum{};
  for (const Block3D<T> &block : _Blocks) sum += block.getBaseBlock().getN();
#ifdef MPI_ENABLED
  mpi().reduceAndBcast(sum, MPI_SUM);
  return sum;
#else
  return sum;
#endif
}

template <typename T>
std::size_t BlockGeometry3D<T>::getOwnedCellNum() const {
  std::size_t sum{};
  for (const Block3D<T> &block : _Blocks) {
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
void BlockGeometry3D<T>::DivideBlocks(int blocknum, int blockXNum, int blockYNum, int blockZNum) {
  _BlockAABBs.clear();
  _BlockAABBs.reserve(blocknum);
  if (blockXNum == 0 || blockYNum == 0 || blockZNum == 0) {
    // default scheme
    DivideBlock3D(_BaseBlock, blocknum, _BlockAABBs);
  } else {
    // manually divide
    DivideBlock3D(_BaseBlock, blockXNum, blockYNum, blockZNum, _BlockAABBs);
  }
}

template <typename T>
void BlockGeometry3D<T>::CreateBlocks(int blocknum, int blockXNum, int blockYNum, int blockZNum) {
  DivideBlocks(blocknum);

  _Blocks.clear();
  _Blocks.reserve(_BlockAABBs.size());
  _BasicBlocks.clear();
  _BasicBlocks.reserve(_BlockAABBs.size());
  // create blocks
  int blockid = 0;
  const T voxsize = _BaseBlock.getVoxelSize();
  for (const AABB<int, 3> &blockaabb : _BlockAABBs) {
    Vector<T, 3> MIN =
      (blockaabb.getMin() - Vector<int,3>{_overlap}) * voxsize + _BaseBlock.getMin();
    Vector<T, 3> MAX =
      (blockaabb.getMax() - Vector<int,3>{_overlap-1}) * voxsize + _BaseBlock.getMin();
    AABB<T, 3> aabb(MIN, MAX);
    _Blocks.emplace_back(aabb, blockaabb, blockid, voxsize, _overlap);
    _BasicBlocks.emplace_back(voxsize, aabb, blockaabb, blockid);
    blockid++;
  }
  // The block set was replaced; plans built against the old one are stale.
  ++_geometryGeneration;
}

template <typename T>
void BlockGeometry3D<T>::SetupNbrs() {
  for (Block3D<T> &block : _Blocks) {
    int id = block.getBlockId();
    std::vector<Block3D<T> *> &nbrsvec = block.getNeighbors();
    nbrsvec.clear();
    for (Block3D<T> &blockn : _Blocks) {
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
#include "geometry/block_geometry3d_comm.hh"
#include "geometry/block_geometry3d_decomp.hh"
#include "geometry/block_geometry3d_helper.hh"
