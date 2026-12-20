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

// field_transfer.hh
// old-field exchange helper used by the BlockFieldManager rebuild paths

#pragma once

#include "data_struct/field_struct.h"
#include "parallel/mpi_manager.h"

#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <memory>
#include <vector>

namespace field_transfer {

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

}  // namespace field_transfer
