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

// legacy_comm.h
//
// Benchmark-local reconstruction of the pre-plan per-communicator exchange:
// one MPI_Isend/MPI_Irecv per DistributedComm, one buffer per block per
// communicator, and the old barrier at the top of the step.  It exists only so
// plain_comm can measure the old path against the current commplan on the same
// geometry and cells; production code never includes it.

#pragma once

#ifdef MPI_ENABLED

#include <mpi.h>

#include <cstddef>
#include <vector>

#include "parallel/mpi_manager.h"

namespace flblegacy {

template <typename T, unsigned int Q, typename LatticeMgr>
void localFullCopy(LatticeMgr& lattice, bool all) {
  auto& blocks = lattice.getBlockLats();
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (std::size_t bi = 0; bi < blocks.size(); ++bi) {
    auto& bl = blocks[bi];
    const auto& comm = bl.getBlock().getCommunicator();
    const std::vector<SharedComm>& list = all ? comm.AllComm.Comms : comm.Comm.Comms;
    for (const SharedComm& sc : list) {
      auto& nbl = lattice.findBlockLat(sc.SendBlockId);
      const std::size_t size = sc.SendRecvCells.size();
      for (unsigned int k = 0; k < Q; ++k) {
        const auto& nArr = nbl.template getField<POP<T, Q>>().getField(k);
        auto& arr = bl.template getField<POP<T, Q>>().getField(k);
        for (std::size_t i = 0; i < size; i += 2) {
          arr.set(sc.SendRecvCells[i + 1], nArr[sc.SendRecvCells[i]]);
        }
      }
    }
  }
}

template <typename T, unsigned int Q, typename LatticeMgr>
void mpiFullCommunicate(LatticeMgr& lattice, bool all) {
  auto& blocks = lattice.getBlockLats();
  using Buffer = std::vector<T>;
  std::vector<std::vector<Buffer>> sendBuffers(blocks.size());
  std::vector<std::vector<Buffer>> recvBuffers(blocks.size());
  std::vector<MPI_Request> sendRequests;
  std::vector<MPI_Request> recvRequests;

  mpi().barrier();

  for (std::size_t bi = 0; bi < blocks.size(); ++bi) {
    auto& bl = blocks[bi];
    const auto& comm = bl.getBlock().getCommunicator();
    const std::vector<DistributedComm>& sends =
      all ? comm.AllMPIComm.Sends : comm.MPIComm.Sends;
    sendBuffers[bi].resize(sends.size());
    for (std::size_t ci = 0; ci < sends.size(); ++ci) {
      const std::vector<std::size_t>& cells = sends[ci].Cells;
      Buffer& buffer = sendBuffers[bi][ci];
      buffer.resize(cells.size() * Q);
      std::size_t idx = 0;
      for (unsigned int k = 0; k < Q; ++k) {
        const auto& arr = bl.template getField<POP<T, Q>>().getField(k);
        for (std::size_t id : cells) buffer[idx++] = arr[id];
      }
      MPI_Request request;
      mpi().iSend(buffer.data(), static_cast<int>(buffer.size()), sends[ci].TargetRank,
                  &request, sends[ci].TargetBlockId);
      sendRequests.push_back(request);
    }
  }

  for (std::size_t bi = 0; bi < blocks.size(); ++bi) {
    auto& bl = blocks[bi];
    const auto& comm = bl.getBlock().getCommunicator();
    const std::vector<DistributedComm>& recvs =
      all ? comm.AllMPIComm.Recvs : comm.MPIComm.Recvs;
    recvBuffers[bi].resize(recvs.size());
    for (std::size_t ci = 0; ci < recvs.size(); ++ci) {
      const std::vector<std::size_t>& cells = recvs[ci].Cells;
      Buffer& buffer = recvBuffers[bi][ci];
      buffer.resize(cells.size() * Q);
      MPI_Request request;
      mpi().iRecv(buffer.data(), static_cast<int>(buffer.size()), recvs[ci].TargetRank,
                  &request, bl.getBlock().getBlockId());
      recvRequests.push_back(request);
    }
  }

  if (!sendRequests.empty()) {
    MPI_Waitall(static_cast<int>(sendRequests.size()), sendRequests.data(), MPI_STATUSES_IGNORE);
  }

  std::size_t reqidx = 0;
  for (std::size_t bi = 0; bi < blocks.size(); ++bi) {
    auto& bl = blocks[bi];
    const auto& comm = bl.getBlock().getCommunicator();
    const std::vector<DistributedComm>& recvs =
      all ? comm.AllMPIComm.Recvs : comm.MPIComm.Recvs;
    for (std::size_t ci = 0; ci < recvs.size(); ++ci) {
      MPI_Wait(&recvRequests[reqidx++], MPI_STATUS_IGNORE);
      const std::vector<std::size_t>& cells = recvs[ci].Cells;
      const Buffer& buffer = recvBuffers[bi][ci];
      std::size_t idx = 0;
      for (unsigned int k = 0; k < Q; ++k) {
        auto& arr = bl.template getField<POP<T, Q>>().getField(k);
        for (std::size_t id : cells) arr[id] = buffer[idx++];
      }
    }
  }
}

template <typename T, unsigned int Q, typename LatticeMgr>
void fullCommunicate(LatticeMgr& lattice, bool all) {
  localFullCopy<T, Q>(lattice, all);
  mpiFullCommunicate<T, Q>(lattice, all);
}

template <typename FieldMgr>
void localFieldCopy(FieldMgr& fm, bool all) {
  auto& fields = fm.getBlockFields();
  using FieldType = typename FieldMgr::field_type;
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (std::size_t bi = 0; bi < fields.size(); ++bi) {
    auto& bf = fields[bi];
    const auto& comm = bf.getBlock().getCommunicator();
    const std::vector<SharedComm>& list = all ? comm.AllComm.Comms : comm.Comm.Comms;
    for (const SharedComm& sc : list) {
      auto& nbf = *fm.findBlockField(sc.SendBlockId);
      const std::size_t size = sc.SendRecvCells.size();
      for (unsigned int a = 0; a < FieldType::array_dim; ++a) {
        const auto& nArr = nbf.getField(a);
        auto& arr = bf.getField(a);
        for (std::size_t i = 0; i < size; i += 2) {
          arr[sc.SendRecvCells[i + 1]] = nArr[sc.SendRecvCells[i]];
        }
      }
    }
  }
}

template <typename FieldMgr>
void mpiFieldCommunicate(FieldMgr& fm, bool all) {
  auto& fields = fm.getBlockFields();
  using FieldType = typename FieldMgr::field_type;
  using T = typename FieldType::value_type;
  using Buffer = std::vector<T>;
  std::vector<std::vector<Buffer>> sendBuffers(fields.size());
  std::vector<std::vector<Buffer>> recvBuffers(fields.size());
  std::vector<MPI_Request> sendRequests;
  std::vector<MPI_Request> recvRequests;

  mpi().barrier();

  for (std::size_t bi = 0; bi < fields.size(); ++bi) {
    auto& bf = fields[bi];
    const auto& comm = bf.getBlock().getCommunicator();
    const std::vector<DistributedComm>& sends =
      all ? comm.AllMPIComm.Sends : comm.MPIComm.Sends;
    sendBuffers[bi].resize(sends.size());
    for (std::size_t ci = 0; ci < sends.size(); ++ci) {
      const std::vector<std::size_t>& cells = sends[ci].Cells;
      Buffer& buffer = sendBuffers[bi][ci];
      buffer.resize(cells.size() * FieldType::array_dim);
      std::size_t idx = 0;
      for (unsigned int a = 0; a < FieldType::array_dim; ++a) {
        const auto& arr = bf.getField(a);
        for (std::size_t id : cells) buffer[idx++] = arr[id];
      }
      MPI_Request request;
      mpi().iSend(buffer.data(), static_cast<int>(buffer.size()), sends[ci].TargetRank,
                  &request, sends[ci].TargetBlockId);
      sendRequests.push_back(request);
    }
  }

  for (std::size_t bi = 0; bi < fields.size(); ++bi) {
    auto& bf = fields[bi];
    const auto& comm = bf.getBlock().getCommunicator();
    const std::vector<DistributedComm>& recvs =
      all ? comm.AllMPIComm.Recvs : comm.MPIComm.Recvs;
    recvBuffers[bi].resize(recvs.size());
    for (std::size_t ci = 0; ci < recvs.size(); ++ci) {
      const std::vector<std::size_t>& cells = recvs[ci].Cells;
      Buffer& buffer = recvBuffers[bi][ci];
      buffer.resize(cells.size() * FieldType::array_dim);
      MPI_Request request;
      mpi().iRecv(buffer.data(), static_cast<int>(buffer.size()), recvs[ci].TargetRank,
                  &request, bf.getBlock().getBlockId());
      recvRequests.push_back(request);
    }
  }

  if (!sendRequests.empty()) {
    MPI_Waitall(static_cast<int>(sendRequests.size()), sendRequests.data(), MPI_STATUSES_IGNORE);
  }

  std::size_t reqidx = 0;
  for (std::size_t bi = 0; bi < fields.size(); ++bi) {
    auto& bf = fields[bi];
    const auto& comm = bf.getBlock().getCommunicator();
    const std::vector<DistributedComm>& recvs =
      all ? comm.AllMPIComm.Recvs : comm.MPIComm.Recvs;
    for (std::size_t ci = 0; ci < recvs.size(); ++ci) {
      MPI_Wait(&recvRequests[reqidx++], MPI_STATUS_IGNORE);
      const std::vector<std::size_t>& cells = recvs[ci].Cells;
      const Buffer& buffer = recvBuffers[bi][ci];
      std::size_t idx = 0;
      for (unsigned int a = 0; a < FieldType::array_dim; ++a) {
        auto& arr = bf.getField(a);
        for (std::size_t id : cells) arr[id] = buffer[idx++];
      }
    }
  }
}

template <typename FieldMgr>
void fieldCommunicate(FieldMgr& fm, bool all) {
  localFieldCopy(fm, all);
  mpiFieldCommunicate(fm, all);
}

}  // namespace flblegacy

#endif  // MPI_ENABLED
