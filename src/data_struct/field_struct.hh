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

// field_struct.hh

#pragma once

#include "data_struct/field_struct.h"
// shared plan post/wait/unpack runner
#include "parallel/plan_runner.h"

#include <limits>
#include <memory>

namespace field_transfer_detail {

// Supplies the old fields for a geometry rebuild.  The old block set is global
// (every rank assigns new blocks from it), while each rank only owns the old
// blocks assigned to it.  Under MPI the owned old field values are gathered so
// a new block can be rebuilt from an old block that lived on another rank.
template <typename FieldType, typename FloatType, unsigned int Dim>
class OldFieldExchange {
 public:
  using value_type = typename FieldType::value_type;
  using BlockFieldT = BlockField<FieldType, FloatType, Dim>;
  static constexpr unsigned int array_dim = FieldType::array_dim;

  void gather(BlockGeometryHelper<FloatType, Dim>& GeoHelper,
              const std::vector<BlockFieldT>& Fields,
              const std::vector<char>& needed) {
    const auto& oldBlocks = GeoHelper.getAllOldBasicBlocks();
    const std::size_t nOld = oldBlocks.size();
    localIndex_.assign(nOld, -1);
    remote_.clear();
    remote_.resize(nOld);

    const int rank = mpi().getRank();
    const int size = mpi().getSize();
    const std::size_t ownRank = static_cast<std::size_t>(rank);
    const auto& allOldIds = GeoHelper.getAllOldBlockIndices();
    std::vector<std::vector<int>> idsByRank(static_cast<std::size_t>(size));
    bool hasOld = false;
    for (int r = 0; r < size; ++r) {
      if (static_cast<std::size_t>(r) < allOldIds.size() && !allOldIds[r].empty()) {
        idsByRank[static_cast<std::size_t>(r)] = allOldIds[static_cast<std::size_t>(r)];
        hasOld = true;
      }
    }
    if (!hasOld) {
      const auto& curIds = GeoHelper.getAllBlockIndices();
      for (int r = 0; r < size; ++r) {
        if (static_cast<std::size_t>(r) < curIds.size()) {
          idsByRank[static_cast<std::size_t>(r)] = curIds[static_cast<std::size_t>(r)];
          hasOld = true;
        }
      }
    }
    if (!hasOld || ownRank >= idsByRank.size() ||
        idsByRank[ownRank].size() != Fields.size()) {
      if (size == 1 && Fields.size() == nOld) {
        idsByRank.assign(1, {});
        idsByRank[0].resize(nOld);
        for (std::size_t id = 0; id < nOld; ++id)
          idsByRank[0][id] = static_cast<int>(id);
      } else {
        std::cerr << "[BlockFieldManager] old field/block mapping mismatch: rank "
                  << rank << " has " << Fields.size() << " old fields, old block "
                     "assignment lists " << (ownRank < idsByRank.size() ? idsByRank[ownRank].size() : 0)
                  << " blocks, old geometry has " << nOld << " blocks\n";
        exit(1);
      }
    }

    // The old field arrays are sized by the old full block (base plus
    // overlap); index them in that frame, not by the base cell count.
    const int oldOverlap = GeoHelper.getOverlap();
    std::vector<std::size_t> blockN(nOld, 0);
    for (std::size_t id = 0; id < nOld; ++id)
      blockN[id] = oldBlocks[id].getExtBlock(oldOverlap).getN();
    std::vector<std::size_t> blockElems(nOld, 0);
    for (std::size_t id = 0; id < nOld; ++id)
      blockElems[id] = blockN[id] * array_dim;

    std::vector<std::size_t> blockOffset(nOld, 0);
    std::vector<char> seen(nOld, 0);
    std::vector<std::size_t> rankElems(static_cast<std::size_t>(size), 0);
    std::size_t totalElems = 0;
    for (int r = 0; r < size; ++r) {
      for (int id : idsByRank[static_cast<std::size_t>(r)]) {
        if (id < 0 || static_cast<std::size_t>(id) >= nOld) {
          std::cerr << "[BlockFieldManager] old block id " << id
                    << " is outside the old geometry (" << nOld << " blocks)\n";
          exit(1);
        }
        const std::size_t uid = static_cast<std::size_t>(id);
        if (seen[uid]) {
          std::cerr << "[BlockFieldManager] old block " << id
                    << " is assigned to more than one rank\n";
          exit(1);
        }
        seen[uid] = 1;
        blockOffset[uid] = totalElems;
        rankElems[static_cast<std::size_t>(r)] += blockElems[uid];
        totalElems += blockElems[uid];
      }
    }
    for (std::size_t id = 0; id < nOld; ++id) {
      if (!seen[id]) {
        std::cerr << "[BlockFieldManager] old block " << id
                  << " is not assigned to any rank\n";
        exit(1);
      }
    }
    for (std::size_t iblock = 0; iblock < idsByRank[ownRank].size(); ++iblock)
      localIndex_[static_cast<std::size_t>(idsByRank[ownRank][iblock])] =
        static_cast<int>(iblock);

#ifdef MPI_ENABLED
    if (size > 1) {
      std::vector<value_type> sendbuf;
      sendbuf.reserve(rankElems[ownRank]);
      for (std::size_t iblock = 0; iblock < idsByRank[ownRank].size(); ++iblock) {
        const int id = idsByRank[ownRank][iblock];
        const std::size_t N = blockN[static_cast<std::size_t>(id)];
        if (Fields[iblock].getField(0).size() != N) {
          std::cerr << "[BlockFieldManager] old field size mismatch: rank " << rank
                    << " local field " << iblock << " has "
                    << Fields[iblock].getField(0).size() << " cells, old block "
                    << id << " has " << N << "\n";
          exit(1);
        }
        for (unsigned int a = 0; a < array_dim; ++a) {
          const auto& arr = Fields[iblock].getField(a);
          for (std::size_t cell = 0; cell < N; ++cell) sendbuf.push_back(arr[cell]);
        }
      }

      const std::size_t elemBytes = sizeof(value_type);
      const std::size_t totalBytes = totalElems * elemBytes;
      if (totalBytes > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        std::cerr << "[BlockFieldManager] old field exchange is "
                  << totalBytes << " bytes, above the MPI count limit\n";
        MPI_Abort(MPI_COMM_WORLD, 1);
      }
      std::vector<int> counts(static_cast<std::size_t>(size));
      std::vector<int> displs(static_cast<std::size_t>(size));
      std::size_t offset = 0;
      for (int r = 0; r < size; ++r) {
        counts[static_cast<std::size_t>(r)] =
          static_cast<int>(rankElems[static_cast<std::size_t>(r)] * elemBytes);
        displs[static_cast<std::size_t>(r)] = static_cast<int>(offset * elemBytes);
        offset += rankElems[static_cast<std::size_t>(r)];
      }
      if (sendbuf.empty()) sendbuf.resize(1);
      std::vector<value_type> recvbuf(totalElems);
      MPI_Allgatherv(sendbuf.data(), counts[ownRank], MPI_BYTE,
                     recvbuf.data(), counts.data(), displs.data(), MPI_BYTE,
                     MPI_COMM_WORLD);

      for (std::size_t id = 0; id < nOld; ++id) {
        if (localIndex_[id] >= 0 || !needed[id]) continue;
        const std::size_t N = blockN[id];
        const value_type* src = recvbuf.data() + blockOffset[id];
        remote_[id] = std::make_unique<FieldType>(N);
        for (unsigned int a = 0; a < array_dim; ++a) {
          auto& arr = remote_[id]->getField(a);
          for (std::size_t cell = 0; cell < N; ++cell)
            arr[cell] = src[static_cast<std::size_t>(a) * N + cell];
        }
      }
    }
#else
    (void)needed;
#endif
  }

  const FieldType& get(const std::vector<BlockFieldT>& Fields, std::size_t id) const {
    if (localIndex_[id] >= 0) {
      return static_cast<const FieldType&>(Fields[static_cast<std::size_t>(localIndex_[id])]);
    }
    if (remote_[id]) return *remote_[id];
    std::cerr << "[BlockFieldManager] no old field available for block " << id
              << " (it was neither local nor requested from its owner rank)\n";
    exit(1);
  }

 private:
  std::vector<int> localIndex_;
  std::vector<std::unique_ptr<FieldType>> remote_;
};

}  // namespace field_transfer_detail


// BlockField

template <typename FieldType, typename FloatType, unsigned int Dim>
BlockField<FieldType, FloatType, Dim>::BlockField(Block<FloatType, Dim>& block)
    : FieldType(block.getN()), _Block(block) {
  constructInDevice();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
BlockField<FieldType, FloatType, Dim>::BlockField(
  Block<FloatType, Dim>& block, datatype initvalue)
    : FieldType(block.getN(), initvalue), _Block(block) {
  constructInDevice();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
BlockField<FieldType, FloatType, Dim>::BlockField(const BlockField& blockF)
    : FieldType(blockF), _Block(blockF._Block) {
  constructInDevice();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
BlockField<FieldType, FloatType, Dim>::BlockField(BlockField&& blockF) noexcept
    : FieldType(std::move(blockF)), _Block(blockF._Block) {
  constructInDevice();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
BlockField<FieldType, FloatType, Dim>::~BlockField() {
#ifdef __CUDACC__
  if (dev_BlockField) cuda_free(dev_BlockField);
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockField<FieldType, FloatType, Dim>::constructInDevice() {
#ifdef __CUDACC__
  dev_BlockField = cuda_malloc<cudev_BlockFieldType>(1);
  // temp host object
  cudev_BlockFieldType temp(this->get_devptr());
  // copy to device
  host_to_device(dev_BlockField, &temp, 1);
#endif
}

#ifdef MPI_ENABLED

template <typename FieldType, typename FloatType, unsigned int Dim>
template <typename buffer_type>
void BlockField<FieldType, FloatType, Dim>::packSend(
  std::size_t commIdx, buffer_type& buffer, std::size_t offset, bool all) {
  const std::vector<DistributedComm>& sends =
    all ? _Block.getCommunicator().AllMPIComm.Sends : _Block.getCommunicator().MPIComm.Sends;
  const std::vector<std::size_t>& cells = sends[commIdx].Cells;
  for (unsigned int iArr = 0; iArr < array_dim; ++iArr) {
    const auto& Array = FieldType::getField(iArr);
    for (std::size_t id : cells) {
      buffer[offset] = Array[id];
      ++offset;
    }
  }
}

template <typename FieldType, typename FloatType, unsigned int Dim>
template <typename buffer_type>
void BlockField<FieldType, FloatType, Dim>::unpackRecv(
  std::size_t commIdx, const buffer_type& buffer, std::size_t offset, bool all) {
  const std::vector<DistributedComm>& recvs =
    all ? _Block.getCommunicator().AllMPIComm.Recvs : _Block.getCommunicator().MPIComm.Recvs;
  const std::vector<std::size_t>& cells = recvs[commIdx].Cells;
  for (unsigned int iArr = 0; iArr < array_dim; ++iArr) {
    auto& Array = FieldType::getField(iArr);
    for (std::size_t id : cells) {
      Array[id] = buffer[offset];
      ++offset;
    }
  }
}

template <typename FieldType, typename FloatType, unsigned int Dim>
template <bool Coarse, typename buffer_type>
void BlockField<FieldType, FloatType, Dim>::packCrossSend(
  const DistributedComm& comm, buffer_type& buffer, std::size_t offset) {
  // Aver packs the 2^Dim-cell average of each coarse cell, Intp the
  // interpolated value of each refined cell; the layout is the same.
  static constexpr std::size_t SendSize = flbcomm::AverSrcNum(Dim);
  const std::vector<std::size_t>& sends = comm.Cells;
  std::size_t bufidx = offset;
  for (unsigned int iArr = 0; iArr < array_dim; ++iArr) {
    const auto& Array = FieldType::getField(iArr);
    if constexpr (Coarse) {
      for (std::size_t id = 0; id < sends.size(); id += SendSize) {
        buffer[bufidx] = getAverage<FloatType, Dim>(Array, id, sends);
        ++bufidx;
      }
    } else {
      for (std::size_t id = 0; id < sends.size();) {
        Interpolation<FloatType, Dim>(buffer, bufidx, Array, sends, id);
      }
    }
  }
}

template <typename FieldType, typename FloatType, unsigned int Dim>
template <typename buffer_type>
void BlockField<FieldType, FloatType, Dim>::unpackCrossRecv(
  const DistributedComm& comm, const buffer_type& buffer, std::size_t offset) {
  const std::vector<std::size_t>& recvs = comm.Cells;
  std::size_t bufidx = offset;
  for (unsigned int iArr = 0; iArr < array_dim; ++iArr) {
    auto& Array = FieldType::getField(iArr);
    for (std::size_t id : recvs) {
      Array[id] = buffer[bufidx];
      ++bufidx;
    }
  }
}

#endif


// BlockFieldManager

template <typename FieldType, typename FloatType, unsigned int Dim>
BlockFieldManager<FieldType, FloatType, Dim>::BlockFieldManager(
  BlockGeometry<FloatType, Dim>& blockgeometry)
    : _BlockGeo(blockgeometry), _tagBase(flbcomm::allocateFieldTagBase()) {
  _Fields.reserve(_BlockGeo.getBlocks().size());
  for (Block<FloatType, Dim>& block : _BlockGeo.getBlocks()) {
    _Fields.emplace_back(block);
  }
  InitDeviceData();
  _fieldsGeneration = _BlockGeo.getGeometryGeneration();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
BlockFieldManager<FieldType, FloatType, Dim>::BlockFieldManager(
  BlockGeometry<FloatType, Dim>& blockgeometry, datatype initvalue)
    : _BlockGeo(blockgeometry), _tagBase(flbcomm::allocateFieldTagBase()) {
  _Fields.reserve(_BlockGeo.getBlocks().size());
  for (Block<FloatType, Dim>& block : _BlockGeo.getBlocks()) {
    _Fields.emplace_back(block, initvalue);
  }
  InitDeviceData();
  _fieldsGeneration = _BlockGeo.getGeometryGeneration();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
BlockFieldManager<FieldType, FloatType, Dim>::BlockFieldManager(
  const BlockFieldManager& blockFManager)
    : _Fields(blockFManager._Fields),
      _fieldsGeneration(blockFManager._fieldsGeneration),
      _BlockGeo(blockFManager._BlockGeo), _tagBase(blockFManager._tagBase) {
  InitDeviceData();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
BlockFieldManager<FieldType, FloatType, Dim>::BlockFieldManager(
  BlockFieldManager&& blockFManager) noexcept
    : _Fields(std::move(blockFManager._Fields)),
      _fieldsGeneration(blockFManager._fieldsGeneration),
      _BlockGeo(blockFManager._BlockGeo), _tagBase(blockFManager._tagBase) {
#ifdef __CUDACC__
  // The source keeps its own table/mirror; its destructor frees them.  The
  // moved-to manager builds a fresh table from the block fields it now owns.
  InitDeviceData();
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::InitDeviceData() {
#ifdef __CUDACC__
  std::size_t FieldNum = _Fields.size();
  dev_Fields = cuda_malloc<cudev_BlockFieldType*>(FieldNum);
  cudev_BlockFieldType* host_Data[FieldNum];
  for (std::size_t i = 0; i < FieldNum; ++i) host_Data[i] = _Fields[i].get_devObj();
  host_to_device(dev_Fields, host_Data, FieldNum);
  constructInDevice();
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
BlockField<FieldType, FloatType, Dim>*
BlockFieldManager<FieldType, FloatType, Dim>::findBlockField(int blockid) {
  for (BlockField<FieldType, FloatType, Dim>& blockF : _Fields) {
    if (blockF.getBlock().getBlockId() == blockid) return &blockF;
  }
  std::cerr << "[BlockFieldManager]: can't find blockF with blockid " << blockid
            << std::endl;
  exit(1);
}


#ifdef __CUDACC__

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::constructInDevice() {
  dev_BlockFieldManager = cuda_malloc<cudev_BlockFieldManagerType>(1);
  // temp host object
  cudev_BlockFieldManagerType temp(dev_Fields);
  // copy to device
  host_to_device(dev_BlockFieldManager, &temp, 1);
}

#endif


template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::InitAndComm() {
  Init();
  AllCommunicate();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::InitAndComm(datatype initvalue) {
  Init(initvalue);
  AllCommunicate();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::InitAndComm(
  BlockGeometryHelper<FloatType, Dim>& GeoHelper) {
  Init(GeoHelper);
  AllCommunicate();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::InitAndComm(
  BlockGeometryHelper<FloatType, Dim>& GeoHelper, datatype initvalue) {
  Init(GeoHelper, initvalue);
  AllCommunicate();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::Init() {
#ifdef MPI_ENABLED
  resetCommPlans();
#endif
  if (canReuseFields()) {
    resetFields(datatype{});
    return;
  }
  _Fields.clear();
  _Fields.reserve(_BlockGeo.getBlocks().size());
  for (Block<FloatType, Dim>& block : _BlockGeo.getBlocks()) {
    _Fields.emplace_back(block);
  }
  _fieldsGeneration = _BlockGeo.getGeometryGeneration();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::Init(datatype initvalue) {
#ifdef MPI_ENABLED
  resetCommPlans();
#endif
  if (canReuseFields()) {
    resetFields(initvalue);
    return;
  }
  _Fields.clear();
  _Fields.reserve(_BlockGeo.getBlocks().size());
  for (Block<FloatType, Dim>& block : _BlockGeo.getBlocks()) {
    _Fields.emplace_back(block, initvalue);
  }
  _fieldsGeneration = _BlockGeo.getGeometryGeneration();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::NonFieldInit(datatype initvalue) {
#ifdef MPI_ENABLED
  resetCommPlans();
#endif
  if (canReuseFields()) {
    resetFields(initvalue);
    return;
  }
  _Fields.clear();
  _Fields.reserve(_BlockGeo.getBlocks().size());
  for (Block<FloatType, Dim>& block : _BlockGeo.getBlocks()) {
    _Fields.emplace_back(block, initvalue);
  }
  _fieldsGeneration = _BlockGeo.getGeometryGeneration();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::Init(
  BlockGeometryHelper<FloatType, Dim>& GeoHelper) {
  // The old set must stay alive until the transfer finishes, so peak storage
  // is old + new; this is inherent to an arbitrary block remap.  reserve()
  // removes the extra vector-growth copies on top of it.
  std::vector<BlockField<FieldType, FloatType, Dim>> NewFields;
  NewFields.reserve(_BlockGeo.getBlocks().size());
  for (Block<FloatType, Dim>& block : _BlockGeo.getBlocks()) {
    NewFields.emplace_back(block);
  }
  // data transfer
  FieldDataTransfer(GeoHelper, NewFields);
  _Fields.swap(NewFields);
  _fieldsGeneration = _BlockGeo.getGeometryGeneration();
#ifdef MPI_ENABLED
  resetCommPlans();
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::Init(
  BlockGeometryHelper<FloatType, Dim>& GeoHelper, datatype initvalue) {
  // See the note in the overload above: old and new coexist during transfer.
  std::vector<BlockField<FieldType, FloatType, Dim>> NewFields;
  NewFields.reserve(_BlockGeo.getBlocks().size());
  for (Block<FloatType, Dim>& block : _BlockGeo.getBlocks()) {
    NewFields.emplace_back(block, initvalue);
  }
  // data transfer
  FieldDataTransfer(GeoHelper, NewFields);
  _Fields.swap(NewFields);
  _fieldsGeneration = _BlockGeo.getGeometryGeneration();
#ifdef MPI_ENABLED
  resetCommPlans();
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
template <typename FlagFieldType, typename Func>
void BlockFieldManager<FieldType, FloatType, Dim>::InitCopy(
  BlockGeometryHelper<FloatType, Dim>& GeoHelper, datatype initvalue,
  const BlockFieldManager<FlagFieldType, FloatType, Dim>& FlagFManager, std::uint8_t flag,
  const Func& func) {
  std::vector<BlockField<FieldType, FloatType, Dim>> NewFields;
  NewFields.reserve(_BlockGeo.getBlocks().size());
  for (Block<FloatType, Dim>& block : _BlockGeo.getBlocks()) {
    NewFields.emplace_back(block, initvalue);
  }
  // func
  // forEach(FlagFManager, flag, func); but this is operate on NewFields
  int iblock = 0;
  for (Block<FloatType, Dim>& blockgeo : _BlockGeo.getBlocks()) {
    auto& field = NewFields[iblock];
    const auto& flagarr = FlagFManager.getBlockField(iblock).getField(0);
    blockgeo.forEach(flagarr, flag, [&field, &func](std::size_t id) { func(field, id); });
    ++iblock;
  }
  // data transfer
  FieldDataCopyTransfer(GeoHelper, NewFields);
  _Fields.swap(NewFields);
  _fieldsGeneration = _BlockGeo.getGeometryGeneration();
#ifdef MPI_ENABLED
  resetCommPlans();
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::FieldDataTransfer(
  BlockGeometryHelper<FloatType, Dim>& GeoHelper,
  std::vector<BlockField<FieldType, FloatType, Dim>>& NewFields) {
  static_assert(Dim == 2, "FieldDataTransfer only support 2D");
  if constexpr (!FieldType::isField) {
    return;
  }
  const auto& oldBlocks = GeoHelper.getAllOldBasicBlocks();
  if (oldBlocks.empty()) return;
  std::vector<char> needed(oldBlocks.size(), 0);
  for (const BlockField<FieldType, FloatType, Dim>& NewField : NewFields) {
    const BasicBlock<FloatType, Dim>& newbaseblock = NewField.getBlock().getBaseBlock();
    for (std::size_t id = 0; id < oldBlocks.size(); ++id) {
      if (isOverlapped(newbaseblock, oldBlocks[id])) needed[id] = 1;
    }
  }
  field_transfer_detail::OldFieldExchange<FieldType, FloatType, Dim> exchange;
  exchange.gather(GeoHelper, _Fields, needed);
  const int oldOverlap = GeoHelper.getOverlap();
  // copy from old field to new field
#pragma omp parallel for num_threads(Thread_Num)
  for (std::size_t inewblock = 0; inewblock < NewFields.size(); ++inewblock) {
    BlockField<FieldType, FloatType, Dim>& NewField = NewFields[inewblock];
    const Block<FloatType, Dim>& newblock = NewField.getBlock();
    const BasicBlock<FloatType, Dim>& newbaseblock = newblock.getBaseBlock();
    std::uint8_t Level = newblock.getLevel();
    // find overlapped old block field
    for (std::size_t id = 0; id < oldBlocks.size(); ++id) {
      const BasicBlock<FloatType, Dim>& baseblock = oldBlocks[id];
      if (isOverlapped(newbaseblock, baseblock)) {
        const FieldType& Field = exchange.get(_Fields, id);
        const BasicBlock<FloatType, Dim>& block = baseblock.getExtBlock(oldOverlap);
        if (Level == block.getLevel()) {
          // copy
          FieldCopy2D(Field, NewField, block, baseblock, newblock, newbaseblock);
        } else if (Level > block.getLevel()) {
          // interp
          FieldInterpolation2D(Field, NewField, block, baseblock, newblock, newbaseblock);
        } else if (Level < block.getLevel()) {
          // average
          FieldAverage2D(Field, NewField, block, baseblock, newblock, newbaseblock);
        }
      }
    }
  }
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::FieldDataCopyTransfer(
  BlockGeometryHelper<FloatType, Dim>& GeoHelper,
  std::vector<BlockField<FieldType, FloatType, Dim>>& NewFields) {
  const auto& oldBlocks = GeoHelper.getAllOldBasicBlocks();
  if (oldBlocks.empty()) return;
  std::vector<char> needed(oldBlocks.size(), 0);
  for (const BlockField<FieldType, FloatType, Dim>& NewField : NewFields) {
    const BasicBlock<FloatType, Dim>& newbaseblock = NewField.getBlock().getBaseBlock();
    for (std::size_t id = 0; id < oldBlocks.size(); ++id) {
      if (isOverlapped(newbaseblock, oldBlocks[id])) needed[id] = 1;
    }
  }
  field_transfer_detail::OldFieldExchange<FieldType, FloatType, Dim> exchange;
  exchange.gather(GeoHelper, _Fields, needed);
  const int oldOverlap = GeoHelper.getOverlap();
  // copy from old field to new field
#pragma omp parallel for num_threads(Thread_Num)
  for (std::size_t inewblock = 0; inewblock < NewFields.size(); ++inewblock) {
    BlockField<FieldType, FloatType, Dim>& NewField = NewFields[inewblock];
    const Block<FloatType, Dim>& newblock = NewField.getBlock();
    const BasicBlock<FloatType, Dim>& newbaseblock = newblock.getBaseBlock();
    std::uint8_t Level = newblock.getLevel();
    // find overlapped old block field
    for (std::size_t id = 0; id < oldBlocks.size(); ++id) {
      const BasicBlock<FloatType, Dim>& baseblock = oldBlocks[id];
      if (isOverlapped(newbaseblock, baseblock)) {
        const FieldType& Field = exchange.get(_Fields, id);
        const BasicBlock<FloatType, Dim>& block = baseblock.getExtBlock(oldOverlap);
        if (Level == block.getLevel()) {
          // copy
          FieldCopy2D(Field, NewField, block, baseblock, newblock, newbaseblock);
        }
      }
    }
  }
}


template <typename FieldType, typename FloatType, unsigned int Dim>
template <typename LatSet>
void BlockFieldManager<FieldType, FloatType, Dim>::SetupBoundary(
  const AABB<FloatType, Dim>& block, datatype bdvalue) {
  int iblock = 0;
  for (Block<FloatType, Dim>& blockgeo : _BlockGeo.getBlocks()) {
    auto& field = _Fields[iblock];
    blockgeo.template SetupBoundary<FieldType, LatSet>(block, field, bdvalue);
    ++iblock;
  }
  AllNormalCommunicate();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
template <typename LatSet>
void BlockFieldManager<FieldType, FloatType, Dim>::SetupBoundary(
  datatype fromvalue, datatype voidvalue, datatype bdvalue) {
  int iblock = 0;
  for (Block<FloatType, Dim>& blockgeo : _BlockGeo.getBlocks()) {
    auto& field = _Fields[iblock];
    blockgeo.template SetupBoundary<FieldType, LatSet>(
      field, fromvalue, voidvalue, bdvalue);
    ++iblock;
  }
  AllNormalCommunicate();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::ReadOctree(
  Octree<FloatType>* tree, datatype stlflag) {
  int iblock = 0;
  for (Block<FloatType, Dim>& blockgeo : _BlockGeo.getBlocks()) {
    auto& field = _Fields[iblock];
    blockgeo.template ReadOctree<FieldType>(tree, field, stlflag);
    ++iblock;
  }
  AllNormalCommunicate();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
template <typename LatSet>
void BlockFieldManager<FieldType, FloatType, Dim>::CleanLonelyFlags(
  std::uint8_t flag, std::uint8_t voidflag, unsigned int lonelyth, bool recursive) {
  static_assert(std::is_same<datatype, std::uint8_t>::value,
    "CleanLonelyFlags only works for uint8_t");
  bool cleaned = false;
  // statistic info
  std::size_t total{};
  int iblock = 0;
  for (Block<FloatType, Dim>& blockgeo : _BlockGeo.getBlocks()) {
    auto& field = _Fields[iblock];
    blockgeo.template CleanLonelyFlags<FieldType, LatSet>(
      field, flag, voidflag, lonelyth, cleaned, total);
    ++iblock;
  }
  AllNormalCommunicate();

  if (cleaned) {
    MPI_RANK(0)
    std::cout << "[BlockFieldManager::CleanLonelyFlags]: " << total
              << " lonely cells cleaned" << std::endl;

    if (recursive) CleanLonelyFlags<LatSet>(flag, voidflag, lonelyth, recursive);
  }
}

template <typename FieldType, typename FloatType, unsigned int Dim>
template <typename Func>
void BlockFieldManager<FieldType, FloatType, Dim>::forEachField(const Func& func) {
  for (BlockField<FieldType, FloatType, Dim>& blockF : _Fields) {
    func(blockF);
  }
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::InitValue(datatype initvalue) {
  for (BlockField<FieldType, FloatType, Dim>& blockF : _Fields) {
    blockF.Init(initvalue);
  }
}

template <typename FieldType, typename FloatType, unsigned int Dim>
template <typename Func>
void BlockFieldManager<FieldType, FloatType, Dim>::forEach(const Func& func) {
  int iblock = 0;
  for (Block<FloatType, Dim>& blockgeo : _BlockGeo.getBlocks()) {
    BlockField<FieldType, FloatType, Dim>& blockfield = _Fields[iblock];
    blockgeo.forEach([&blockfield, &func](std::size_t id) { func(blockfield, id); });
    ++iblock;
  }
}

template <typename FieldType, typename FloatType, unsigned int Dim>
template <typename Func>
void BlockFieldManager<FieldType, FloatType, Dim>::forEachInner(const Func& func) {
  for (const auto& blockfield : this->getBlockFields()) {
    const auto& field = blockfield.getFieldType().getField(0);
    const auto& blockxd = blockfield.getBlock();
    const int overlap = blockxd.getOverlap();
    const int Nx = blockxd.getNx();
    const int Ny = blockxd.getNy();
    const int Nz = blockxd.getNz();

    if constexpr (Dim == 2) {
      for (int j = overlap; j < Ny - overlap; ++j) {
        for (int i = overlap; i < Nx - overlap; ++i) {
          std::size_t id = j * Nx + i;
          func(field[id]);
        }
      }
    } else if constexpr (Dim == 3) {
      std::size_t NxNy = Nx * Ny;
      for (int k = overlap; k < Nz - overlap; ++k) {
        for (int j = overlap; j < Ny - overlap; ++j) {
          for (int i = overlap; i < Nx - overlap; ++i) {
            std::size_t id = k * NxNy + j * Nx + i;
            func(field[id]);
          }
        }
      }
    }
  }
}

template <typename FieldType, typename FloatType, unsigned int Dim>
template <typename Func, typename Func1>
void BlockFieldManager<FieldType, FloatType, Dim>::forEach_TransFlag(
  const Func& func, const Func1& func1) {
  int iblock = 0;
  for (Block<FloatType, Dim>& blockgeo : _BlockGeo.getBlocks()) {
    GenericArray<bool> TransFlag(blockgeo.getN(), false);
    BlockField<FieldType, FloatType, Dim>& blockfield = _Fields[iblock];
    for (std::size_t id = 0; id < blockgeo.getN(); ++id) {
      TransFlag[id] = func(blockfield, id);
    }
    for (std::size_t id = 0; id < blockgeo.getN(); ++id) {
      if (TransFlag[id]) {
        func1(blockfield, id);
      }
    }
    ++iblock;
  }
}

template <typename FieldType, typename FloatType, unsigned int Dim>
template <typename Func>
void BlockFieldManager<FieldType, FloatType, Dim>::forEach(
  const AABB<FloatType, Dim>& AABBs, const Func& func) {
  int iblock = 0;
  for (Block<FloatType, Dim>& blockgeo : _BlockGeo.getBlocks()) {
    auto& field = _Fields[iblock];
    blockgeo.forEach(AABBs, [&field, &func](std::size_t id) { func(field, id); });
    ++iblock;
  }
}

template <typename FieldType, typename FloatType, unsigned int Dim>
template <typename FlagFieldType, typename Func>
void BlockFieldManager<FieldType, FloatType, Dim>::forEach(
  const AABB<FloatType, Dim>& AABBs,
  const BlockFieldManager<FlagFieldType, FloatType, Dim>& FlagFManager, std::uint8_t flag,
  const Func& func) {
  int iblock = 0;
  for (Block<FloatType, Dim>& blockgeo : _BlockGeo.getBlocks()) {
    auto& field = _Fields[iblock];
    const auto& flagarr = FlagFManager.getBlockField(iblock).getField(0);
    blockgeo.forEach(
      AABBs, flagarr, flag, [&field, &func](std::size_t id) { func(field, id); });
    ++iblock;
  }
}

template <typename FieldType, typename FloatType, unsigned int Dim>
template <typename FlagFieldType, typename Func>
void BlockFieldManager<FieldType, FloatType, Dim>::forEach(
  const BlockFieldManager<FlagFieldType, FloatType, Dim>& FlagFManager, std::uint8_t flag,
  const Func& func) {
  int iblock = 0;
  for (Block<FloatType, Dim>& blockgeo : _BlockGeo.getBlocks()) {
    auto& field = _Fields[iblock];
    const auto& flagarr = FlagFManager.getBlockField(iblock).getField(0);
    blockgeo.forEach(flagarr, flag, [&field, &func](std::size_t id) { func(field, id); });
    ++iblock;
  }
}

template <typename FieldType, typename FloatType, unsigned int Dim>
template <typename FieldTypeX, typename Func>
void BlockFieldManager<FieldType, FloatType, Dim>::forEach(
  const BlockFieldManager<FieldTypeX, FloatType, Dim>& BlockFM, const Func& func) {
  int iblock = 0;
  for (Block<FloatType, Dim>& blockgeo : _BlockGeo.getBlocks()) {
    auto& thisbfield = _Fields[iblock];
    const auto& bfield = BlockFM.getBlockField(iblock);
    blockgeo.forEach(
      [&thisbfield, &bfield, &func](std::size_t id) { func(thisbfield, bfield, id); });
    ++iblock;
  }
}


#ifdef MPI_ENABLED

// Build the coalesced plan for the plain normal (all == false) or all
// (all == true) exchange.  Same ordering rule as the lattice
// full exchange: the links are keyed by (receiver block, sender block), which
// is the same pair on both ends and unique per link.  The tag comes from this
// manager's reserved range, so the plan can be in flight while another field
// or a lattice exchange is pending.
template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::initFieldPlan(bool all,
                                                                std::size_t depth) {
  auto commsOf = [&](std::size_t bi, bool send) -> const std::vector<DistributedComm>& {
    const auto& comm = _Fields[bi].getBlock().getCommunicator();
    if (all) return send ? comm.AllMPIComm.Sends : comm.AllMPIComm.Recvs;
    return send ? comm.MPIComm.Sends : comm.MPIComm.Recvs;
  };
  // Field exchanges use their own tag range so that a field exchange may be
  // in flight while a lattice exchange is posted (the hidden step): both are
  // then pending on MPI_COMM_WORLD, and MPI matches on (communicator, source,
  // tag) alone.  Each manager owns two slots; normal and all use +0/+1, so two
  // field managers can also be in flight at the same time.
  flbcomm::CommPlan<buffer_type>& plan = all ? _allPlans[depth] : _normalPlans[depth];
  flbcomm::buildPlan<buffer_type>(
    _Fields.size(), static_cast<std::size_t>(_BlockGeo.getMaxLevel()), depth,
    _BlockGeo.getGeometryGeneration(),
    [&](std::size_t bi) { return _Fields[bi].getBlock().getLevel(); },
    [&](std::size_t bi, bool send, std::vector<flbcomm::CommRef>& refs) {
      const std::vector<DistributedComm>& comms = commsOf(bi, send);
      const int self = _Fields[bi].getBlock().getBlockId();
      for (std::size_t ci = 0; ci < comms.size(); ++ci) {
        const int peerBlock = comms[ci].TargetBlockId;
        const int tag = _tagBase + (all ? 1 : 0);
        const int receiver = send ? peerBlock : self;
        const int sender = send ? self : peerBlock;
        refs.push_back(flbcomm::CommRef{
          bi, ci, 0, comms[ci].TargetRank, tag,
          flbcomm::LinkKey{receiver, sender, 0, 0},
          comms[ci].Cells.size() * FieldType::array_dim});
      }
    },
    plan, all ? "BlockFieldManager all plan" : "BlockFieldManager normal plan");
}

// Same lazy per-depth lookup as the lattice: grow the vector up to `depth` on
// first use and build that entry once.
template <typename FieldType, typename FloatType, unsigned int Dim>
flbcomm::CommPlan<typename BlockFieldManager<FieldType, FloatType, Dim>::buffer_type>&
BlockFieldManager<FieldType, FloatType, Dim>::planFor(bool all, std::size_t depth) {
  std::vector<flbcomm::CommPlan<buffer_type>>& plans = all ? _allPlans : _normalPlans;
  const std::size_t maxDepth = static_cast<std::size_t>(_BlockGeo.getMaxLevel());
  if (depth > maxDepth) depth = maxDepth;
  if (plans.size() <= depth) plans.resize(depth + 1);
  flbcomm::CommPlan<buffer_type>& plan = plans[depth];
  if (!plan.Ready) initFieldPlan(all, depth);
  checkPlanGeneration(plan);
  return plan;
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::postFieldPlan(
  flbcomm::CommPlan<buffer_type>& plan, bool all) {
  flbcomm::postPlan(
    plan,
    [&](const flbcomm::CommRef& r, buffer_type& buffer, std::size_t offset) {
      _Fields[r.Block].packSend(r.Comm, buffer, offset, all);
    });
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::finishFieldPlan(
  flbcomm::CommPlan<buffer_type>& plan, bool all) {
  flbcomm::waitSends(plan);
  flbcomm::finishRecvs(
    plan,
    [&](const flbcomm::CommRef& r, const buffer_type& buffer, std::size_t offset) {
      _Fields[r.Block].unpackRecv(r.Comm, buffer, offset, all);
    });
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::runFieldPlan(
  flbcomm::CommPlan<buffer_type>& plan, bool all) {
  postFieldPlan(plan, all);
  finishFieldPlan(plan, all);
}

// Scatter-add plan: reverse the normal link direction so a block's halo cells
// are shipped to the owner block and accumulated there.  Senders read
// MPIComm.Recvs (the halo cells) and receivers write MPIComm.Sends (the owner
// base cells); the two lists describe the same physical cells in the same
// order.  The link key is (receiver, sender) as usual, so both ends agree.
template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::initScatterPlan() {
  flbcomm::CommPlan<buffer_type>& plan = _scatterPlans[0];
  const int tag = _tagBase + flbcomm::FieldScatterSlot;
  flbcomm::buildPlan<buffer_type>(
    _Fields.size(), _BlockGeo.getGeometryGeneration(),
    [](std::size_t, bool) { return true; },
    [&](std::size_t bi, bool send, std::vector<flbcomm::CommRef>& refs) {
      const auto& comm = _Fields[bi].getBlock().getCommunicator();
      const std::vector<DistributedComm>& comms =
        send ? comm.MPIComm.Recvs : comm.MPIComm.Sends;
      const int self = _Fields[bi].getBlock().getBlockId();
      for (std::size_t ci = 0; ci < comms.size(); ++ci) {
        const int peerBlock = comms[ci].TargetBlockId;
        const int receiver = send ? peerBlock : self;
        const int sender = send ? self : peerBlock;
        refs.push_back(flbcomm::CommRef{
          bi, ci, 0, comms[ci].TargetRank, tag,
          flbcomm::LinkKey{receiver, sender, 0, 0},
          comms[ci].Cells.size() * FieldType::array_dim});
      }
    },
    plan, "BlockFieldManager scatter-add plan");
}

template <typename FieldType, typename FloatType, unsigned int Dim>
flbcomm::CommPlan<typename BlockFieldManager<FieldType, FloatType, Dim>::buffer_type>&
BlockFieldManager<FieldType, FloatType, Dim>::scatterPlanFor() {
  if (_scatterPlans.empty()) _scatterPlans.resize(1);
  flbcomm::CommPlan<buffer_type>& plan = _scatterPlans[0];
  if (!plan.Ready) initScatterPlan();
  checkPlanGeneration(plan);
  return plan;
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::MPINormalCommunicate(
  std::int64_t count) {
  const std::size_t depth =
    flbcomm::activeDepth(count, static_cast<std::size_t>(_BlockGeo.getMaxLevel()));
  runFieldPlan(planFor(false, depth), false);
}




// Aver (fine -> coarse) and Intp (coarse -> fine) differ only in the conversion
// and the direction of the level filter.  The plan shape matches the lattice:
// one message per peer, refs keyed by (receiver block, sender block), a fixed
// tag, and independent send/receive level filters.
template <typename FieldType, typename FloatType, unsigned int Dim>
const std::vector<DistributedComm>&
BlockFieldManager<FieldType, FloatType, Dim>::crossComms(flbcomm::CrossMode mode,
                                                         std::size_t block, bool send) {
  const auto& comm = _Fields[block].getBlock().getCommunicator();
  const bool aver = flbcomm::crossIsAver(mode);
  const bool all = flbcomm::crossIsAll(mode);
  if (aver) {
    return all ? (send ? comm.AllMPIComm.AverSends : comm.AllMPIComm.AverRecvs)
               : (send ? comm.MPIComm.AverSends : comm.MPIComm.AverRecvs);
  }
  return all ? (send ? comm.AllMPIComm.IntpSends : comm.AllMPIComm.IntpRecvs)
             : (send ? comm.MPIComm.IntpSends : comm.MPIComm.IntpRecvs);
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::initCrossPlan(flbcomm::CrossMode mode,
                                                                std::size_t depth) {
  const bool aver = flbcomm::crossIsAver(mode);
  const bool all = flbcomm::crossIsAll(mode);
  std::vector<flbcomm::CommPlan<buffer_type>>& plans =
    aver ? (all ? _allAverPlans : _averPlans)
         : (all ? _allIntpPlans : _intpPlans);
  flbcomm::CommPlan<buffer_type>& plan = plans[depth];
  const std::size_t maxLevel = static_cast<std::size_t>(_BlockGeo.getMaxLevel());
  const int tag = _tagBase + flbcomm::fieldTagSlot(mode);
  flbcomm::buildPlan<buffer_type>(
    _Fields.size(), _BlockGeo.getGeometryGeneration(),
    [&](std::size_t bi, bool send) {
      const int deLevel = static_cast<int>(maxLevel - _Fields[bi].getBlock().getLevel());
      if (aver) {
        return send ? (deLevel + 1 <= static_cast<int>(depth) &&
                       _Fields[bi].getBlock().getLevel() != 0)
                    : (deLevel <= static_cast<int>(depth));
      }
      return send ? (deLevel - 1 <= static_cast<int>(depth) && deLevel != 0)
                  : (deLevel <= static_cast<int>(depth));
    },
    [&](std::size_t bi, bool send, std::vector<flbcomm::CommRef>& refs) {
      const std::vector<DistributedComm>& comms = crossComms(mode, bi, send);
      const int self = _Fields[bi].getBlock().getBlockId();
      for (std::size_t ci = 0; ci < comms.size(); ++ci) {
        const int peerBlock = comms[ci].TargetBlockId;
        const int receiver = send ? peerBlock : self;
        const int sender = send ? self : peerBlock;
        refs.push_back(flbcomm::CommRef{
          bi, ci, 0, comms[ci].TargetRank, tag,
          flbcomm::LinkKey{receiver, sender, 0, 0},
          send ? _Fields[bi].crossSendSize(comms[ci])
               : _Fields[bi].crossRecvSize(comms[ci])});
      }
    },
    plan,
    aver ? (all ? "BlockFieldManager all-aver plan" : "BlockFieldManager aver plan")
         : (all ? "BlockFieldManager all-intp plan" : "BlockFieldManager intp plan"));
}

template <typename FieldType, typename FloatType, unsigned int Dim>
flbcomm::CommPlan<typename BlockFieldManager<FieldType, FloatType, Dim>::buffer_type>&
BlockFieldManager<FieldType, FloatType, Dim>::crossPlanFor(flbcomm::CrossMode mode,
                                                           std::size_t depth) {
  const bool aver = flbcomm::crossIsAver(mode);
  const bool all = flbcomm::crossIsAll(mode);
  std::vector<flbcomm::CommPlan<buffer_type>>& plans =
    aver ? (all ? _allAverPlans : _averPlans)
         : (all ? _allIntpPlans : _intpPlans);
  const std::size_t maxDepth = static_cast<std::size_t>(_BlockGeo.getMaxLevel());
  if (depth > maxDepth) depth = maxDepth;
  if (plans.size() <= depth) plans.resize(depth + 1);
  flbcomm::CommPlan<buffer_type>& plan = plans[depth];
  if (!plan.Ready) initCrossPlan(mode, depth);
  checkPlanGeneration(plan);
  return plan;
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::runCrossPlan(flbcomm::CrossMode mode,
                                                                std::size_t depth) {
  flbcomm::CommPlan<buffer_type>& plan = crossPlanFor(mode, depth);
  const bool aver = flbcomm::crossIsAver(mode);
  flbcomm::runPlan(
    plan,
    [&](const flbcomm::CommRef& r, buffer_type& buffer, std::size_t offset) {
      const auto& comms = crossComms(mode, r.Block, true);
      if (aver) {
        _Fields[r.Block].template packCrossSend<true>(comms[r.Comm], buffer, offset);
      } else {
        _Fields[r.Block].template packCrossSend<false>(comms[r.Comm], buffer, offset);
      }
    },
    [&](const flbcomm::CommRef& r, const buffer_type& buffer, std::size_t offset) {
      const auto& comms = crossComms(mode, r.Block, false);
      _Fields[r.Block].unpackCrossRecv(comms[r.Comm], buffer, offset);
    });
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::MPIAverCommunicate() {
  runCrossPlan(flbcomm::CrossMode::Aver,
               static_cast<std::size_t>(_BlockGeo.getMaxLevel()));
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::MPIAverCommunicate(
  std::int64_t count) {
  runCrossPlan(flbcomm::CrossMode::Aver,
               flbcomm::activeDepth(count, static_cast<std::size_t>(_BlockGeo.getMaxLevel())));
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::MPIIntpCommunicate() {
  runCrossPlan(flbcomm::CrossMode::Intp,
               static_cast<std::size_t>(_BlockGeo.getMaxLevel()));
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::MPIIntpCommunicate(
  std::int64_t count) {
  runCrossPlan(flbcomm::CrossMode::Intp,
               flbcomm::activeDepth(count, static_cast<std::size_t>(_BlockGeo.getMaxLevel())));
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::AllMPIAverCommunicate() {
  runCrossPlan(flbcomm::CrossMode::AllAver,
               static_cast<std::size_t>(_BlockGeo.getMaxLevel()));
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::AllMPIIntpCommunicate() {
  runCrossPlan(flbcomm::CrossMode::AllIntp,
               static_cast<std::size_t>(_BlockGeo.getMaxLevel()));
}


template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::AllMPINormalCommunicate(
  std::int64_t count) {
  const std::size_t depth =
    flbcomm::activeDepth(count, static_cast<std::size_t>(_BlockGeo.getMaxLevel()));
  runFieldPlan(planFor(true, depth), true);
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::AllMPIAverCommunicate(
  std::int64_t count) {
  runCrossPlan(flbcomm::CrossMode::AllAver,
               flbcomm::activeDepth(count, static_cast<std::size_t>(_BlockGeo.getMaxLevel())));
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::AllMPIIntpCommunicate(
  std::int64_t count) {
  runCrossPlan(flbcomm::CrossMode::AllIntp,
               flbcomm::activeDepth(count, static_cast<std::size_t>(_BlockGeo.getMaxLevel())));
}
#endif


template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::PostNormalCommunicate() {
  static constexpr unsigned int ArrayDim = FieldType::array_dim;
#pragma omp parallel for num_threads(Thread_Num)
  for (BlockField<FieldType, FloatType, Dim>& blockF : _Fields) {
    // normal communicate
    const Block<FloatType, Dim>& block = blockF.getBlock();
    const Communicator& communicator = block.getCommunicator();
    const std::vector<SharedComm>& comms = communicator.Comm.Comms;

    for (const SharedComm& comm : comms) {
      const BlockField<FieldType, FloatType, Dim>& nblockF =
        _Fields[_BlockGeo.findBlockIndex(comm.SendBlockId)];
      const std::size_t size = comm.SendRecvCells.size();
      for (unsigned int iArr = 0; iArr < ArrayDim; ++iArr) {
        const auto& nArray = nblockF.getField(iArr);
        auto& Array = blockF.getField(iArr);
        for (std::size_t i = 0; i < size; i += 2) {
          Array[comm.SendRecvCells[i + 1]] = nArray[comm.SendRecvCells[i]];
        }
      }
    }
  }

#ifdef MPI_ENABLED
  assert(!_normalPosted);
  const std::size_t depth = static_cast<std::size_t>(_BlockGeo.getMaxLevel());
  postFieldPlan(planFor(false, depth), false);
  _normalPosted = true;
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::FinishNormalCommunicate() {
#ifdef MPI_ENABLED
  assert(_normalPosted);
  const std::size_t depth = static_cast<std::size_t>(_BlockGeo.getMaxLevel());
  finishFieldPlan(planFor(false, depth), false);
  _normalPosted = false;
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::NormalCommunicate() {
  PostNormalCommunicate();
  FinishNormalCommunicate();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::AverCommunicate() {
  static constexpr unsigned int ArrayDim = FieldType::array_dim;
  static constexpr std::size_t SendRecvPairSize = flbcomm::AverPairStride(Dim);
  static constexpr std::size_t RecvOffset = flbcomm::AverSrcNum(Dim);
#pragma omp parallel for num_threads(Thread_Num)
  for (BlockField<FieldType, FloatType, Dim>& blockF : _Fields) {
    // average communicate
    const Block<FloatType, Dim>& block = blockF.getBlock();
    const Communicator& communicator = block.getCommunicator();
    const std::vector<SharedComm>& comms = communicator.Comm.AverComm;

    for (const SharedComm& comm : comms) {
      const BlockField<FieldType, FloatType, Dim>& nblockF =
        _Fields[_BlockGeo.findBlockIndex(comm.SendBlockId)];
      const std::size_t size = comm.SendRecvCells.size();
      for (unsigned int iArr = 0; iArr < ArrayDim; ++iArr) {
        const auto& nArray = nblockF.getField(iArr);
        auto& Array = blockF.getField(iArr);
        for (std::size_t i = 0; i < size; i += SendRecvPairSize) {
          flbcomm::checkCellIndex(comm.SendRecvCells[i + RecvOffset], blockF.getBlock().getN(),
                                  block.getBlockId(), comm.SendBlockId,
                                  "BlockFieldManager::AverCommunicate");
          Array[comm.SendRecvCells[i + RecvOffset]] =
            getAverage<FloatType, Dim>(nArray, i, comm.SendRecvCells);
        }
      }
    }
  }

#ifdef MPI_ENABLED
  MPIAverCommunicate();
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::IntpCommunicate() {
  static constexpr unsigned int ArrayDim = FieldType::array_dim;
  static constexpr std::size_t SendRecvPairSize = flbcomm::AverPairStride(Dim);
  static constexpr std::size_t RecvOffset = flbcomm::AverSrcNum(Dim);
#pragma omp parallel for num_threads(Thread_Num)
  for (BlockField<FieldType, FloatType, Dim>& blockF : _Fields) {
    // interp communicate
    const Block<FloatType, Dim>& block = blockF.getBlock();
    const Communicator& communicator = block.getCommunicator();
    const std::vector<SharedComm>& comms = communicator.Comm.IntpComm;

    for (const SharedComm& comm : comms) {
      const BlockField<FieldType, FloatType, Dim>& nblockF =
        _Fields[_BlockGeo.findBlockIndex(comm.SendBlockId)];
      const std::size_t size = comm.SendRecvCells.size();
      for (unsigned int iArr = 0; iArr < ArrayDim; ++iArr) {
        const auto& nArray = nblockF.getField(iArr);
        auto& Array = blockF.getField(iArr);
        for (std::size_t id = 0; id < size;) {
          // Interpolation() writes through recvs[recvidx++], i.e. the slot right
          // after the sources; check it before the call, the same slot the Aver
          // path indexes explicitly.
          flbcomm::checkCellIndex(comm.SendRecvCells[id + RecvOffset], block.getN(),
                                  block.getBlockId(), comm.SendBlockId,
                                  "BlockFieldManager::IntpCommunicate");
          Interpolation<FloatType, Dim>(Array, nArray, comm.SendRecvCells, id);
        }
      }
    }
  }

#ifdef MPI_ENABLED
  MPIIntpCommunicate();
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::Communicate() {
  NormalCommunicate();
  AverCommunicate();
  IntpCommunicate();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::NormalScatterAddCommunicate() {
  static constexpr unsigned int ArrayDim = FieldType::array_dim;
  using value_type = typename FieldType::value_type;

  // Local shared links: the pair is (owner_cell_in_neighbour, this_halo_cell).
  // Keep the sender order deterministic by block id, and clear the halo after
  // consuming it so a second call in the same step (e.g. at output) is a no-op.
  struct LocalEvent {
    int senderId;
    int receiverId;
    std::size_t senderField;
    std::size_t commIdx;
  };
  std::vector<LocalEvent> local;
  for (std::size_t s = 0; s < _Fields.size(); ++s) {
    const BlockField<FieldType, FloatType, Dim>& senderF = _Fields[s];
    const int senderId = senderF.getBlock().getBlockId();
    const std::vector<SharedComm>& comms =
      senderF.getBlock().getCommunicator().Comm.Comms;
    for (std::size_t ci = 0; ci < comms.size(); ++ci) {
      local.push_back(LocalEvent{senderId, comms[ci].SendBlockId, s, ci});
    }
  }
  std::sort(local.begin(), local.end(), [](const LocalEvent& a, const LocalEvent& b) {
    if (a.senderId != b.senderId) return a.senderId < b.senderId;
    if (a.receiverId != b.receiverId) return a.receiverId < b.receiverId;
    return a.commIdx < b.commIdx;
  });

#ifdef MPI_ENABLED
  struct RemoteEvent {
    int senderId;
    int receiverId;
    std::size_t recvField;
    std::size_t commIdx;
    const buffer_type* buffer;
    std::size_t offset;
  };
  std::vector<RemoteEvent> remote;
  if (mpi().getSize() > 1 && !_Fields.empty()) {
    flbcomm::CommPlan<buffer_type>& plan = scatterPlanFor();
    flbcomm::postPlan(
      plan,
      [&](const flbcomm::CommRef& r, buffer_type& buffer, std::size_t offset) {
        const BlockField<FieldType, FloatType, Dim>& blockF = _Fields[r.Block];
        const std::vector<std::size_t>& cells =
          blockF.getBlock().getCommunicator().MPIComm.Recvs[r.Comm].Cells;
        std::size_t idx = offset;
        for (unsigned int a = 0; a < ArrayDim; ++a) {
          const auto& Array = blockF.getField(a);
          for (std::size_t id : cells) buffer[idx++] = Array[id];
        }
      });
    // The send buffers have copied the halo values; clear them now.
    for (const flbcomm::CommGroup<buffer_type>& group : plan.Send) {
      for (const flbcomm::CommRef& r : group.Refs) {
        BlockField<FieldType, FloatType, Dim>& blockF = _Fields[r.Block];
        const std::vector<std::size_t>& cells =
          blockF.getBlock().getCommunicator().MPIComm.Recvs[r.Comm].Cells;
        for (unsigned int a = 0; a < ArrayDim; ++a) {
          auto& Array = blockF.getField(a);
          for (std::size_t id : cells) Array[id] = value_type{};
        }
      }
    }
    flbcomm::waitSends(plan);
    if (!plan.Requests.Recv.empty()) {
      MPI_Waitall(static_cast<int>(plan.Requests.Recv.size()),
                  plan.Requests.Recv.data(), MPI_STATUSES_IGNORE);
    }
    for (const flbcomm::CommGroup<buffer_type>& group : plan.Recv) {
      for (const flbcomm::CommRef& r : group.Refs) {
        const int receiverId = _Fields[r.Block].getBlock().getBlockId();
        remote.push_back(RemoteEvent{r.Order.Sender, receiverId, r.Block, r.Comm,
                                     &group.Buffer, r.Offset});
      }
    }
    std::sort(remote.begin(), remote.end(), [](const RemoteEvent& a, const RemoteEvent& b) {
      if (a.senderId != b.senderId) return a.senderId < b.senderId;
      if (a.receiverId != b.receiverId) return a.receiverId < b.receiverId;
      return a.commIdx < b.commIdx;
    });
  }
#endif

  auto applyLocal = [&](const LocalEvent& e) {
    BlockField<FieldType, FloatType, Dim>& senderF = _Fields[e.senderField];
    const SharedComm& comm =
      senderF.getBlock().getCommunicator().Comm.Comms[e.commIdx];
    BlockField<FieldType, FloatType, Dim>& receiverF =
      _Fields[_BlockGeo.findBlockIndex(comm.SendBlockId)];
    const std::size_t pairs = comm.SendRecvCells.size();
    for (unsigned int a = 0; a < ArrayDim; ++a) {
      auto& recvArr = receiverF.getField(a);
      auto& sendArr = senderF.getField(a);
      for (std::size_t i = 0; i < pairs; i += 2) {
        recvArr[comm.SendRecvCells[i]] += sendArr[comm.SendRecvCells[i + 1]];
        sendArr[comm.SendRecvCells[i + 1]] = value_type{};
      }
    }
  };

  std::size_t li = 0;
#ifdef MPI_ENABLED
  std::size_t ri = 0;
  auto applyRemote = [&](const RemoteEvent& e) {
    BlockField<FieldType, FloatType, Dim>& receiverF = _Fields[e.recvField];
    const std::vector<std::size_t>& cells =
      receiverF.getBlock().getCommunicator().MPIComm.Sends[e.commIdx].Cells;
    for (unsigned int a = 0; a < ArrayDim; ++a) {
      auto& recvArr = receiverF.getField(a);
      std::size_t idx = e.offset + static_cast<std::size_t>(a) * cells.size();
      for (std::size_t id : cells) recvArr[id] += (*e.buffer)[idx++];
    }
  };
  while (li < local.size() || ri < remote.size()) {
    bool takeLocal = ri >= remote.size();
    if (!takeLocal && li < local.size()) {
      const LocalEvent& l = local[li];
      const RemoteEvent& r = remote[ri];
      takeLocal = l.senderId != r.senderId ? l.senderId < r.senderId
                                           : l.receiverId <= r.receiverId;
    }
    if (takeLocal) {
      applyLocal(local[li++]);
    } else {
      applyRemote(remote[ri++]);
    }
  }
#else
  for (; li < local.size(); ++li) applyLocal(local[li]);
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::NormalCommunicate(std::int64_t count) {
  static constexpr unsigned int ArrayDim = FieldType::array_dim;
#pragma omp parallel for num_threads(Thread_Num)
  for (BlockField<FieldType, FloatType, Dim>& blockF : _Fields) {
    if (flbcomm::isActive(count, blockF.getBlock().getLevel(),
                          _BlockGeo.getMaxLevel())) {
      // normal communicate
      const Block<FloatType, Dim>& block = blockF.getBlock();
      const Communicator& communicator = block.getCommunicator();
      const std::vector<SharedComm>& comms = communicator.Comm.Comms;

      for (const SharedComm& comm : comms) {
        const BlockField<FieldType, FloatType, Dim>& nblockF =
          _Fields[_BlockGeo.findBlockIndex(comm.SendBlockId)];
        const std::size_t size = comm.SendRecvCells.size();
        for (unsigned int iArr = 0; iArr < ArrayDim; ++iArr) {
          const auto& nArray = nblockF.getField(iArr);
          auto& Array = blockF.getField(iArr);
          for (std::size_t i = 0; i < size; i += 2) {
            Array[comm.SendRecvCells[i + 1]] = nArray[comm.SendRecvCells[i]];
          }
        }
      }
    }
  }

#ifdef MPI_ENABLED
  MPINormalCommunicate(count);
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::AverCommunicate(std::int64_t count) {
  static constexpr unsigned int ArrayDim = FieldType::array_dim;
  static constexpr std::size_t SendRecvPairSize = flbcomm::AverPairStride(Dim);
  static constexpr std::size_t RecvOffset = flbcomm::AverSrcNum(Dim);
  static constexpr FloatType weight = Dim == 2 ? FloatType(0.25) : FloatType(0.125);
#pragma omp parallel for num_threads(Thread_Num)
  for (BlockField<FieldType, FloatType, Dim>& blockF : _Fields) {
    if (flbcomm::isActive(count, blockF.getBlock().getLevel(),
                          _BlockGeo.getMaxLevel())) {
      // average communicate
      const Block<FloatType, Dim>& block = blockF.getBlock();
      const Communicator& communicator = block.getCommunicator();
      const std::vector<SharedComm>& comms = communicator.Comm.AverComm;

      for (const SharedComm& comm : comms) {
        const BlockField<FieldType, FloatType, Dim>& nblockF =
          _Fields[_BlockGeo.findBlockIndex(comm.SendBlockId)];
        const std::size_t size = comm.SendRecvCells.size();
        for (unsigned int iArr = 0; iArr < ArrayDim; ++iArr) {
          const auto& nArray = nblockF.getField(iArr);
          auto& Array = blockF.getField(iArr);
          for (std::size_t i = 0; i < size; i += SendRecvPairSize) {
            flbcomm::checkCellIndex(comm.SendRecvCells[i + RecvOffset],
                                    blockF.getBlock().getN(), blockF.getBlock().getBlockId(),
                                    comm.SendBlockId,
                                    "BlockFieldManager::AverCommunicate(count)");
            Array[comm.SendRecvCells[i + RecvOffset]] =
              getAverage<FloatType, Dim>(nArray, i, comm.SendRecvCells);
          }
        }
      }
    }
  }

#ifdef MPI_ENABLED
  MPIAverCommunicate(count);
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::IntpCommunicate(std::int64_t count) {
  static constexpr unsigned int ArrayDim = FieldType::array_dim;
  static constexpr std::size_t SendRecvPairSize = flbcomm::AverPairStride(Dim);
  static constexpr std::size_t RecvOffset = flbcomm::AverSrcNum(Dim);
#pragma omp parallel for num_threads(Thread_Num)
  for (BlockField<FieldType, FloatType, Dim>& blockF : _Fields) {
    if (flbcomm::isActive(count, blockF.getBlock().getLevel(),
                          _BlockGeo.getMaxLevel())) {
      // interp communicate
      const Block<FloatType, Dim>& block = blockF.getBlock();
      const Communicator& communicator = block.getCommunicator();
      const std::vector<SharedComm>& comms = communicator.Comm.IntpComm;

      for (const SharedComm& comm : comms) {
        const BlockField<FieldType, FloatType, Dim>& nblockF =
          _Fields[_BlockGeo.findBlockIndex(comm.SendBlockId)];
        const std::size_t size = comm.SendRecvCells.size();
        for (unsigned int iArr = 0; iArr < ArrayDim; ++iArr) {
          const auto& nArray = nblockF.getField(iArr);
          auto& Array = blockF.getField(iArr);
          for (std::size_t id = 0; id < size;) {
            flbcomm::checkCellIndex(comm.SendRecvCells[id + RecvOffset], block.getN(),
                                    block.getBlockId(), comm.SendBlockId,
                                    "BlockFieldManager::IntpCommunicate(count)");
            Interpolation<FloatType, Dim>(Array, nArray, comm.SendRecvCells, id);
          }
        }
      }
    }
  }

#ifdef MPI_ENABLED
  MPIIntpCommunicate(count);
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::Communicate(std::int64_t count) {
  NormalCommunicate(count);
  AverCommunicate(count);
  IntpCommunicate(count);
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::PostAllNormalCommunicate() {
  static constexpr unsigned int ArrayDim = FieldType::array_dim;
#pragma omp parallel for num_threads(Thread_Num)
  for (BlockField<FieldType, FloatType, Dim>& blockF : _Fields) {
    // normal communicate
    const Block<FloatType, Dim>& block = blockF.getBlock();
    const Communicator& communicator = block.getCommunicator();
    const std::vector<SharedComm>& comms = communicator.AllComm.Comms;

    for (const SharedComm& comm : comms) {
      const BlockField<FieldType, FloatType, Dim>& nblockF =
        _Fields[_BlockGeo.findBlockIndex(comm.SendBlockId)];
      const std::size_t size = comm.SendRecvCells.size();
      for (unsigned int iArr = 0; iArr < ArrayDim; ++iArr) {
        const auto& nArray = nblockF.getField(iArr);
        auto& Array = blockF.getField(iArr);
        for (std::size_t i = 0; i < size; i += 2) {
          Array[comm.SendRecvCells[i + 1]] = nArray[comm.SendRecvCells[i]];
        }
      }
    }
  }

#ifdef MPI_ENABLED
  assert(!_allPosted);
  const std::size_t depth = static_cast<std::size_t>(_BlockGeo.getMaxLevel());
  postFieldPlan(planFor(true, depth), true);
  _allPosted = true;
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::FinishAllNormalCommunicate() {
#ifdef MPI_ENABLED
  assert(_allPosted);
  const std::size_t depth = static_cast<std::size_t>(_BlockGeo.getMaxLevel());
  finishFieldPlan(planFor(true, depth), true);
  _allPosted = false;
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::AllNormalCommunicate() {
  PostAllNormalCommunicate();
  FinishAllNormalCommunicate();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::AllAverCommunicate() {
  static constexpr unsigned int ArrayDim = FieldType::array_dim;
  static constexpr std::size_t SendRecvPairSize = flbcomm::AverPairStride(Dim);
  static constexpr std::size_t RecvOffset = flbcomm::AverSrcNum(Dim);
#pragma omp parallel for num_threads(Thread_Num)
  for (BlockField<FieldType, FloatType, Dim>& blockF : _Fields) {
    // average communicate
    const Block<FloatType, Dim>& block = blockF.getBlock();
    const Communicator& communicator = block.getCommunicator();
    const std::vector<SharedComm>& comms = communicator.AllComm.AverComm;

    for (const SharedComm& comm : comms) {
      const BlockField<FieldType, FloatType, Dim>& nblockF =
        _Fields[_BlockGeo.findBlockIndex(comm.SendBlockId)];
      const std::size_t size = comm.SendRecvCells.size();
      for (unsigned int iArr = 0; iArr < ArrayDim; ++iArr) {
        const auto& nArray = nblockF.getField(iArr);
        auto& Array = blockF.getField(iArr);
        for (std::size_t i = 0; i < size; i += SendRecvPairSize) {
          flbcomm::checkCellIndex(comm.SendRecvCells[i + RecvOffset], blockF.getBlock().getN(),
                                  blockF.getBlock().getBlockId(), comm.SendBlockId,
                                  "BlockFieldManager::AllAverCommunicate");
          Array[comm.SendRecvCells[i + RecvOffset]] =
            getAverage<FloatType, Dim>(nArray, i, comm.SendRecvCells);
        }
      }
    }
  }

#ifdef MPI_ENABLED
  AllMPIAverCommunicate();
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::AllIntpCommunicate() {
  static constexpr unsigned int ArrayDim = FieldType::array_dim;
  static constexpr std::size_t SendRecvPairSize = flbcomm::AverPairStride(Dim);
  static constexpr std::size_t RecvOffset = flbcomm::AverSrcNum(Dim);
#pragma omp parallel for num_threads(Thread_Num)
  for (BlockField<FieldType, FloatType, Dim>& blockF : _Fields) {
    // interp communicate
    const Block<FloatType, Dim>& block = blockF.getBlock();
    const Communicator& communicator = block.getCommunicator();
    const std::vector<SharedComm>& comms = communicator.AllComm.IntpComm;

    for (const SharedComm& comm : comms) {
      const BlockField<FieldType, FloatType, Dim>& nblockF =
        _Fields[_BlockGeo.findBlockIndex(comm.SendBlockId)];
      const std::size_t size = comm.SendRecvCells.size();
      for (unsigned int iArr = 0; iArr < ArrayDim; ++iArr) {
        const auto& nArray = nblockF.getField(iArr);
        auto& Array = blockF.getField(iArr);
        for (std::size_t id = 0; id < size;) {
          flbcomm::checkCellIndex(comm.SendRecvCells[id + RecvOffset], block.getN(),
                                  block.getBlockId(), comm.SendBlockId,
                                  "BlockFieldManager::AllIntpCommunicate");
          Interpolation<FloatType, Dim>(Array, nArray, comm.SendRecvCells, id);
        }
      }
    }
  }

#ifdef MPI_ENABLED
  AllMPIIntpCommunicate();
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::AllCommunicate() {
  AllNormalCommunicate();
  AllAverCommunicate();
  AllIntpCommunicate();
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::AllNormalCommunicate(
  std::int64_t count) {
  static constexpr unsigned int ArrayDim = FieldType::array_dim;
#pragma omp parallel for num_threads(Thread_Num)
  for (BlockField<FieldType, FloatType, Dim>& blockF : _Fields) {
    if (flbcomm::isActive(count, blockF.getBlock().getLevel(),
                          _BlockGeo.getMaxLevel())) {
      // normal communicate
      const Block<FloatType, Dim>& block = blockF.getBlock();
      const Communicator& communicator = block.getCommunicator();
      const std::vector<SharedComm>& comms = communicator.AllComm.Comms;

      for (const SharedComm& comm : comms) {
        const BlockField<FieldType, FloatType, Dim>& nblockF =
          _Fields[_BlockGeo.findBlockIndex(comm.SendBlockId)];
        const std::size_t size = comm.SendRecvCells.size();
        for (unsigned int iArr = 0; iArr < ArrayDim; ++iArr) {
          const auto& nArray = nblockF.getField(iArr);
          auto& Array = blockF.getField(iArr);
          for (std::size_t i = 0; i < size; i += 2) {
            Array[comm.SendRecvCells[i + 1]] = nArray[comm.SendRecvCells[i]];
          }
        }
      }
    }
  }

#ifdef MPI_ENABLED
  AllMPINormalCommunicate(count);
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::AllAverCommunicate(
  std::int64_t count) {
  static constexpr unsigned int ArrayDim = FieldType::array_dim;
  static constexpr std::size_t SendRecvPairSize = flbcomm::AverPairStride(Dim);
  static constexpr std::size_t RecvOffset = flbcomm::AverSrcNum(Dim);
#pragma omp parallel for num_threads(Thread_Num)
  for (BlockField<FieldType, FloatType, Dim>& blockF : _Fields) {
    if (flbcomm::isActive(count, blockF.getBlock().getLevel(),
                          _BlockGeo.getMaxLevel())) {
      // average communicate
      const Block<FloatType, Dim>& block = blockF.getBlock();
      const Communicator& communicator = block.getCommunicator();
      const std::vector<SharedComm>& comms = communicator.AllComm.AverComm;

      for (const SharedComm& comm : comms) {
        const BlockField<FieldType, FloatType, Dim>& nblockF =
          _Fields[_BlockGeo.findBlockIndex(comm.SendBlockId)];
        const std::size_t size = comm.SendRecvCells.size();
        for (unsigned int iArr = 0; iArr < ArrayDim; ++iArr) {
          const auto& nArray = nblockF.getField(iArr);
          auto& Array = blockF.getField(iArr);
          for (std::size_t i = 0; i < size; i += SendRecvPairSize) {
            flbcomm::checkCellIndex(comm.SendRecvCells[i + RecvOffset],
                                    blockF.getBlock().getN(), blockF.getBlock().getBlockId(),
                                    comm.SendBlockId,
                                    "BlockFieldManager::AllAverCommunicate(count)");
            Array[comm.SendRecvCells[i + RecvOffset]] =
              getAverage<FloatType, Dim>(nArray, i, comm.SendRecvCells);
          }
        }
      }
    }
  }

#ifdef MPI_ENABLED
  AllMPIAverCommunicate(count);
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::AllIntpCommunicate(
  std::int64_t count) {
  static constexpr unsigned int ArrayDim = FieldType::array_dim;
  static constexpr std::size_t RecvOffset = flbcomm::AverSrcNum(Dim);
#pragma omp parallel for num_threads(Thread_Num)
  for (BlockField<FieldType, FloatType, Dim>& blockF : _Fields) {
    if (flbcomm::isActive(count, blockF.getBlock().getLevel(),
                          _BlockGeo.getMaxLevel())) {
      // interp communicate
      const Block<FloatType, Dim>& block = blockF.getBlock();
      const Communicator& communicator = block.getCommunicator();
      const std::vector<SharedComm>& comms = communicator.AllComm.IntpComm;

      for (const SharedComm& comm : comms) {
        const BlockField<FieldType, FloatType, Dim>& nblockF =
          _Fields[_BlockGeo.findBlockIndex(comm.SendBlockId)];
        const std::size_t size = comm.SendRecvCells.size();
        for (unsigned int iArr = 0; iArr < ArrayDim; ++iArr) {
          const auto& nArray = nblockF.getField(iArr);
          auto& Array = blockF.getField(iArr);
          for (std::size_t id = 0; id < size;) {
            flbcomm::checkCellIndex(comm.SendRecvCells[id + RecvOffset], block.getN(),
                                    block.getBlockId(), comm.SendBlockId,
                                    "BlockFieldManager::AllIntpCommunicate(count)");
            Interpolation<FloatType, Dim>(Array, nArray, comm.SendRecvCells, id);
          }
        }
      }
    }
  }

#ifdef MPI_ENABLED
  AllMPIIntpCommunicate(count);
#endif
}

template <typename FieldType, typename FloatType, unsigned int Dim>
void BlockFieldManager<FieldType, FloatType, Dim>::AllCommunicate(std::int64_t count) {
  AllNormalCommunicate(count);
  AllAverCommunicate(count);
  AllIntpCommunicate(count);
}
