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

// block_lattice.hh

#pragma once

#include <algorithm>
#include <utility>

#include "data_struct/block_lattice.h"
// Equilibrium / equilibrium::SecondOrder used below (MPI refinement path)
#include "lbm/equilibrium.h"
// shared plan post/wait/unpack runner (lattice, field and hidden steps)
#include "parallel/plan_runner.h"
// FDM2D used by DynamicBlockLatticeHelper2D::ComputeGradNorm2
#include "data_struct/fdm_solver.h"

template <typename T, typename LatSet, typename TypePack>
void BlockLattice<T, LatSet, TypePack>::initHiddenCommunication() {
  // Phase 1 covers the base slab any same-level exchange can send: one layer
  // for Full/Partial and `overlap` layers for All.  All send lists are subsets
  // of that slab, so one split serves every mode and both overlap widths.
  const int ol = this->getOverlap();
  const int w = ol;
  if constexpr (LatSet::d == 2) {
    for (int j = ol; j < this->getNy() - ol; ++j) {
      for (int i = ol; i < this->getNx() - ol; ++i) {
        const bool edge = i - ol < w || (this->getNx() - ol - 1) - i < w ||
                          j - ol < w || (this->getNy() - ol - 1) - j < w;
        if (edge) _collideFirst.push_back(static_cast<std::size_t>(j) * this->getNx() + i);
      }
    }
  } else if constexpr (LatSet::d == 3) {
    for (int k = ol; k < this->getNz() - ol; ++k) {
      for (int j = ol; j < this->getNy() - ol; ++j) {
        for (int i = ol; i < this->getNx() - ol; ++i) {
          const bool edge = i - ol < w || (this->getNx() - ol - 1) - i < w ||
                            j - ol < w || (this->getNy() - ol - 1) - j < w ||
                            k - ol < w || (this->getNz() - ol - 1) - k < w;
          if (edge) {
            _collideFirst.push_back(static_cast<std::size_t>(k) * this->getProjection()[2] +
                                    static_cast<std::size_t>(j) * this->getProjection()[1] + i);
          }
        }
      }
    }
  }

  // add to _collideLast: every cell that is not in the sending slab (the halo
  // included).  Both paths must collide the same set of cells; the only
  // difference may be whether collision or halo refresh comes first.
  //
  // A full exchange rewrites every population of its receive cells before the
  // next Stream(), so colliding those cells is dead work: _collideLastFull is
  // _collideLast without them.  Partial and All keep _collideLast.
  _isCollideFirst.assign(this->getN(), false);
  for (std::size_t id : _collideFirst) _isCollideFirst[id] = true;
  for (std::size_t id = 0; id < this->getN(); ++id) {
    if (!_isCollideFirst[id]) _collideLast.push_back(id);
  }

  std::vector<bool> isReceive(this->getN(), false);
  const Communicator& communicator = this->getBlock().getCommunicator();
  for (const SharedComm& comm : communicator.Comm.Comms) {
    // normal pair layout: send, recv, send, recv, ...
    for (std::size_t i = 1; i < comm.SendRecvCells.size(); i += 2) {
      isReceive[comm.SendRecvCells[i]] = true;
    }
  }
#ifdef MPI_ENABLED
  for (const DistributedComm& comm : communicator.MPIComm.Recvs) {
    for (std::size_t id : comm.Cells) isReceive[id] = true;
  }
#endif
  for (std::size_t id : _collideLast) {
    if (!isReceive[id]) _collideLastFull.push_back(id);
  }
  _isReceiveFull = std::move(isReceive);
}

template <typename T, typename LatSet, typename TypePack>
template <typename... FIELDPTRS>
BlockLattice<T, LatSet, TypePack>::BlockLattice(Block<T, LatSet::d>& block,
                                                AbstractConverter<T>& conv,
                                                std::tuple<FIELDPTRS...> fieldptrs)
    : BlockLatticeBase<T, LatSet, TypePack>(block, fieldptrs),
      Omega(RefineConverter<T>::getOmegaF(conv.getOMEGA(), block.getLevel())) {
  _Omega = T{1} - Omega;
  fOmega = T{1} - T{0.5} * Omega;

  initHiddenCommunication();

#ifdef __CUDACC__
  InitDeviceData();
#endif
}

// Experimental Partial only: build the direction tables on first use so the
// constructor and the default Full/All exchanges never classify populations.
template <typename T, typename LatSet, typename TypePack>
void BlockLattice<T, LatSet, TypePack>::ensurePartialDirections() const {
  if (_partialDirectionsReady) return;
  const Communicator& communicator = this->getBlock().getCommunicator();
  CommDirection.assign(communicator.Comm.Comms.size(), std::vector<unsigned int>{});
  std::size_t i{};
  for (const SharedComm& comm : communicator.Comm.Comms) {
    flbexperimental::getCommPopDir<LatSet>(comm.Direction, CommDirection[i]);
    ++i;
  }
#ifdef MPI_ENABLED
  RecvDirection.assign(communicator.DirRecvs.size(), std::vector<unsigned int>{});
  i = 0;
  for (const DistributedComm& comm : communicator.DirRecvs) {
    flbexperimental::getCommPopDir<LatSet>(comm.Direction, RecvDirection[i]);
    ++i;
  }
  SendDirection.assign(communicator.DirSends.size(), std::vector<unsigned int>{});
  i = 0;
  for (const DistributedComm& comm : communicator.DirSends) {
    flbexperimental::getCommPopDir<LatSet>(comm.Direction, SendDirection[i]);
    ++i;
  }
#endif
  _partialDirectionsReady = true;
}


template <typename T, typename LatSet, typename TypePack>
void BlockLattice<T, LatSet, TypePack>::Stream() {
  for (unsigned int i = 1; i < LatSet::q; ++i) {
    // this->template getField<POP<T, LatSet::q>>().getField(i).rotate(this->Delta_Index[i]);
    this->template getField<POP<T, LatSet::q>>().getField(i).rotate();
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, typename ArrayType>
void BlockLattice<T, LatSet, TypePack>::ApplyCellDynamics(const ArrayType& flagarr) {
  Cell<T, LatSet, TypePack> cell(0, *this);
  const std::size_t voxNum = this->getVoxNum();
#ifdef _VOX_ENABLED
  const VoxelMap& map = this->getBlock().getVoxelMap();
  if (map.isInitialized()) {
#ifdef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) firstprivate(cell)
#endif
    for (std::size_t id = 0; id < voxNum; ++id) {
      const std::size_t cellId = map[id];
      cell.setId(cellId);
      CELLDYNAMICS::Execute(flagarr[cellId], cell);
    }
    return;
  }
#endif
#ifdef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) firstprivate(cell)
#endif
  for (std::size_t id = 0; id < voxNum; ++id) {
    cell.setId(id);
    CELLDYNAMICS::Execute(flagarr[id], cell);
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS>
void BlockLattice<T, LatSet, TypePack>::ApplyCellDynamics() {
  Cell<T, LatSet, TypePack> cell(0, *this);
  const std::size_t voxNum = this->getVoxNum();
#ifdef _VOX_ENABLED
  const VoxelMap& map = this->getBlock().getVoxelMap();
  if (map.isInitialized()) {
#ifdef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) firstprivate(cell)
#endif
    for (std::size_t id = 0; id < voxNum; ++id) {
      cell.setId(map[id]);
      CELLDYNAMICS::apply(cell);
    }
    return;
  }
#endif
#ifdef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) firstprivate(cell)
#endif
  for (std::size_t id = 0; id < voxNum; ++id) {
    cell.setId(id);
    CELLDYNAMICS::apply(cell);
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS>
void BlockLattice<T, LatSet, TypePack>::ApplyCellDynamics(const Genericvector<std::size_t>& Idx) {
  Cell<T, LatSet, TypePack> cell(0, *this);
#ifdef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) firstprivate(cell)
#endif
  for (std::size_t id : Idx.getvector()) {
    cell.setId(id);
    CELLDYNAMICS::apply(cell);
  }
}

// First half of the hidden communication: collide the base slab a same-level
// exchange can send.  The manager then starts receives and packs sends before
// colliding the rest of the block.
template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, typename ArrayType>
void BlockLattice<T, LatSet, TypePack>::ApplyCellDynamicsWithHiddenCommFirst(
  const ArrayType& flagarr) {
  Cell<T, LatSet, TypePack> cell(0, *this);
#ifdef _HIDDEN_PROFILE
  const double _t0 = MPI_Wtime();
#endif
#ifdef _VOX_ENABLED
  const VoxelMap& map = this->getBlock().getVoxelMap();
  if (map.isInitialized()) {
    const std::size_t voxNum = this->getVoxNum();
    for (std::size_t slot = 0; slot < voxNum; ++slot) {
      const std::size_t cellId = map[slot];
      if (!_isCollideFirst[cellId]) continue;
      cell.setId(cellId);
      CELLDYNAMICS::Execute(flagarr[cellId], cell);
    }
  } else
#endif
  {
    // apply first cell dynamics
    for (std::size_t id : _collideFirst) {
      cell.setId(id);
      CELLDYNAMICS::Execute(flagarr[id], cell);
    }
  }
#ifdef _HIDDEN_PROFILE
  g_hiddenCommProfile.collideFirst += MPI_Wtime() - _t0;
#endif
}

#ifdef MPI_ENABLED
// Pack one communicator into the manager's per-rank send buffer.  The manager
// computes the offset and guarantees the buffer outlives the MPI_Isend.
template <typename T, typename LatSet, typename TypePack>
template <typename buffer_type>
void BlockLattice<T, LatSet, TypePack>::packNormalSend(
  std::size_t commIdx, buffer_type& buffer, std::size_t offset) {
  this->ensurePartialDirections();
  const std::vector<DistributedComm>& sends = this->getBlock().getCommunicator().DirSends;
  const std::vector<std::size_t>& cells = sends[commIdx].Cells;
  for (unsigned int iArr : SendDirection[commIdx]) {
    const auto& Array = this->template getField<POP<T, LatSet::q>>().getField(iArr);
    for (std::size_t id : cells) {
      buffer[offset] = Array[id];
      ++offset;
    }
  }
}

// Unpack one communicator from the manager's per-rank receive buffer.
template <typename T, typename LatSet, typename TypePack>
template <typename buffer_type>
void BlockLattice<T, LatSet, TypePack>::unpackNormalRecv(
  std::size_t commIdx, const buffer_type& buffer, std::size_t offset) {
  this->ensurePartialDirections();
  const std::vector<DistributedComm>& recvs = this->getBlock().getCommunicator().DirRecvs;
  const std::vector<std::size_t>& cells = recvs[commIdx].Cells;
  for (unsigned int iArr : RecvDirection[commIdx]) {
    auto& Array = this->template getField<POP<T, LatSet::q>>().getField(iArr);
    for (std::size_t id : cells) {
      Array[id] = buffer[offset];
      ++offset;
    }
  }
}

// Pack one full-direction communicator (all q populations) into the manager's
// per-rank send buffer.  all selects the wider AllMPIComm cell set.
template <typename T, typename LatSet, typename TypePack>
template <typename buffer_type>
void BlockLattice<T, LatSet, TypePack>::packFullSend(
  std::size_t commIdx, buffer_type& buffer, std::size_t offset, bool all) {
  const std::vector<DistributedComm>& sends =
    all ? this->getBlock().getCommunicator().AllMPIComm.Sends
        : this->getBlock().getCommunicator().MPIComm.Sends;
  const std::vector<std::size_t>& cells = sends[commIdx].Cells;
  for (unsigned int iArr = 0; iArr < LatSet::q; ++iArr) {
    const auto& Array = this->template getField<POP<T, LatSet::q>>().getField(iArr);
    for (std::size_t id : cells) {
      buffer[offset] = Array[id];
      ++offset;
    }
  }
}

// Unpack one full-direction communicator from the manager's per-rank receive
// buffer.
template <typename T, typename LatSet, typename TypePack>
template <typename buffer_type>
void BlockLattice<T, LatSet, TypePack>::unpackFullRecv(
  std::size_t commIdx, const buffer_type& buffer, std::size_t offset, bool all) {
  const std::vector<DistributedComm>& recvs =
    all ? this->getBlock().getCommunicator().AllMPIComm.Recvs
        : this->getBlock().getCommunicator().MPIComm.Recvs;
  const std::vector<std::size_t>& cells = recvs[commIdx].Cells;
  for (unsigned int iArr = 0; iArr < LatSet::q; ++iArr) {
    auto& Array = this->template getField<POP<T, LatSet::q>>().getField(iArr);
    for (std::size_t id : cells) {
      Array[id] = buffer[offset];
      ++offset;
    }
  }
}

#endif

// Second half: collide the remaining cells.  The overlap is still stale here --
// exactly as in a normal communicate, where every cell is collided before the
// halos are refreshed -- so the result does not depend on where the halo
// refresh happens inside the step.  skipReceive leaves out the receive cells
// the full exchange rewrites below.
template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, typename ArrayType>
void BlockLattice<T, LatSet, TypePack>::ApplyCellDynamicsWithHiddenCommLast(
  const ArrayType& flagarr, bool skipReceive) {
  Cell<T, LatSet, TypePack> cell(0, *this);
#ifdef _HIDDEN_PROFILE
  const double _t0 = MPI_Wtime();
#endif
#ifdef _VOX_ENABLED
  const VoxelMap& map = this->getBlock().getVoxelMap();
  if (map.isInitialized()) {
    // The plain path collides every active voxel.  _collideLastFull is built
    // from the communicator at construction and can go stale when
    // InitVoxelMap() re-prunes it, so voxel mode collides every active cell
    // outside the inner ring; a full exchange overwrites receive cells just as
    // in the plain path.
    const std::size_t voxNum = this->getVoxNum();
    for (std::size_t slot = 0; slot < voxNum; ++slot) {
      const std::size_t cellId = map[slot];
      if (_isCollideFirst[cellId]) continue;
      cell.setId(cellId);
      CELLDYNAMICS::Execute(flagarr[cellId], cell);
    }
  } else
#endif
  {
    const std::vector<std::size_t>& cells = skipReceive ? _collideLastFull : _collideLast;
    for (std::size_t id : cells) {
      cell.setId(id);
      CELLDYNAMICS::Execute(flagarr[id], cell);
    }
  }
#ifdef _HIDDEN_PROFILE
  g_hiddenCommProfile.collideLast += MPI_Wtime() - _t0;
#endif
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, typename ArrayType>
void BlockLattice<T, LatSet, TypePack>::ApplyCellDynamicsWithHiddenCommLocal(
  const ArrayType& flagarr) {
  Cell<T, LatSet, TypePack> cell(0, *this);
#ifdef _VOX_ENABLED
  const VoxelMap& map = this->getBlock().getVoxelMap();
  if (map.isInitialized()) {
    // Voxel mode keeps the plain active-cell set (see the Last comment).
    const std::size_t voxNum = this->getVoxNum();
    for (std::size_t slot = 0; slot < voxNum; ++slot) {
      const std::size_t cellId = map[slot];
      cell.setId(cellId);
      CELLDYNAMICS::Execute(flagarr[cellId], cell);
    }
    return;
  }
#endif
  for (std::size_t id = 0; id < this->getN(); ++id) {
    if (_isReceiveFull[id]) continue;
    cell.setId(id);
    CELLDYNAMICS::Execute(flagarr[id], cell);
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename DYNAMICS, typename elementType>
void BlockLattice<T, LatSet, TypePack>::ApplyDynamics(const Genericvector<elementType>& Idx) {
#ifdef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static)
#endif
  for (auto& element : Idx.getvector()) {
    DYNAMICS::apply(element, *this);
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, typename ArrayType>
void BlockLattice<T, LatSet, TypePack>::ApplyInnerCellDynamics(const ArrayType& flagarr) {
  Cell<T, LatSet, TypePack> cell(0, *this);
  if constexpr (LatSet::d == 2) {
#ifdef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) firstprivate(cell)
#endif
    for (int j = this->getOverlap(); j < this->getNy() - this->getOverlap(); ++j) {
      std::size_t id = j * this->getNx() + this->getOverlap();
      for (int i = this->getOverlap(); i < this->getNx() - this->getOverlap(); ++i) {
        cell.setId(id);
        CELLDYNAMICS::Execute(flagarr[id], cell);
        ++id;
      }
    }
  } else if constexpr (LatSet::d == 3) {
#ifdef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) firstprivate(cell)
#endif
    for (int k = this->getOverlap(); k < this->getNz() - this->getOverlap(); ++k) {
      for (int j = this->getOverlap(); j < this->getNy() - this->getOverlap(); ++j) {
        std::size_t id = k * this->getProjection()[2] + j * this->getProjection()[1] +
                         this->getOverlap();
        for (int i = this->getOverlap(); i < this->getNx() - this->getOverlap(); ++i) {
          cell.setId(id);
          CELLDYNAMICS::Execute(flagarr[id], cell);
          ++id;
        }
      }
    }
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS>
void BlockLattice<T, LatSet, TypePack>::ApplyInnerCellDynamics() {
  Cell<T, LatSet, TypePack> cell(0, *this);
  if constexpr (LatSet::d == 2) {
#ifdef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) firstprivate(cell)
#endif
    for (int j = this->getOverlap(); j < this->getNy() - this->getOverlap(); ++j) {
      std::size_t id = j * this->getNx() + this->getOverlap();
      for (int i = this->getOverlap(); i < this->getNx() - this->getOverlap(); ++i) {
        cell.setId(id);
        CELLDYNAMICS::apply(cell);
        ++id;
      }
    }
  } else if constexpr (LatSet::d == 3) {
#ifdef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) firstprivate(cell)
#endif
    for (int k = this->getOverlap(); k < this->getNz() - this->getOverlap(); ++k) {
      for (int j = this->getOverlap(); j < this->getNy() - this->getOverlap(); ++j) {
        std::size_t id = k * this->getProjection()[2] + j * this->getProjection()[1] +
                         this->getOverlap();
        for (int i = this->getOverlap(); i < this->getNx() - this->getOverlap(); ++i) {
          cell.setId(id);
          CELLDYNAMICS::apply(cell);
          ++id;
        }
      }
    }
  }
}


#ifdef __CUDACC__

template <typename T, typename LatSet, typename TypePack>
void BlockLattice<T, LatSet, TypePack>::CuDevStream() {
  CuDevStreamKernel<<<LatSet::q, 1>>>(dev_BlockLat);
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, typename CELLTYPE, typename ArrayType>
void BlockLattice<T, LatSet, TypePack>::CuDevApplyCellDynamics(ArrayType& flagarr) {
  // the launch geometry is a property of the cell's POP storage strategy
  const unsigned int blockSize = CELLTYPE::block_size;
  const unsigned int blockNum = (this->getN() + blockSize - 1) / blockSize;
  CuDevApplyCellDynamicsKernel<T, LatSet, cudev_TypePack, CELLTYPE, CELLDYNAMICS, typename ArrayType::cudev_array_type><<<blockNum, blockSize>>>(dev_BlockLat, flagarr.get_devObj(), this->getN());
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, typename CELLTYPE>
void BlockLattice<T, LatSet, TypePack>::CuDevApplyCellDynamics() {
  // the launch geometry is a property of the cell's POP storage strategy
  const unsigned int blockSize = CELLTYPE::block_size;
  const unsigned int blockNum = (this->getN() + blockSize - 1) / blockSize;
  CuDevApplyCellDynamicsKernel<T, LatSet, cudev_TypePack, CELLTYPE, CELLDYNAMICS><<<blockNum, blockSize>>>(dev_BlockLat, this->getN());
}

#endif


template <typename T, typename LatSet, typename TypePack>
void BlockLattice<T, LatSet, TypePack>::EnableToleranceRho(T rhores) {
  RhoRes = rhores;
  RhoOld.Resize(this->getN());
  for (std::size_t i = 0; i < this->getN(); ++i)
    RhoOld[i] = this->template getField<GenericRho>().get(i);
}

template <typename T, typename LatSet, typename TypePack>
void BlockLattice<T, LatSet, TypePack>::EnableToleranceU(T ures) {
  URes = ures;
  UOld.Resize(this->getN());
  for (std::size_t i = 0; i < this->getN(); ++i)
    UOld[i] = this->template getField<VELOCITY<T, LatSet::d>>().get(i);
}

template <typename T, typename LatSet, typename TypePack>
T BlockLattice<T, LatSet, TypePack>::getToleranceRho() {
  T maxres{};
#ifdef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) reduction(max : maxres)
#endif
  for (std::size_t i = 0; i < this->getN(); ++i) {
    T res = std::abs(this->template getField<GenericRho>().get(i) - RhoOld[i]);
    maxres = res > maxres ? res : maxres;
    RhoOld[i] = this->template getField<GenericRho>().get(i);
  }
  return maxres;
}

template <typename T, typename LatSet, typename TypePack>
T BlockLattice<T, LatSet, TypePack>::getToleranceU() {
  T maxres{};
#ifdef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) reduction(max : maxres)
#endif
  for (std::size_t i = 0; i < this->getN(); ++i) {
    T res0 = std::abs(this->template getField<VELOCITY<T, LatSet::d>>().get(i)[0] - UOld[i][0]);
    T res1 = std::abs(this->template getField<VELOCITY<T, LatSet::d>>().get(i)[1] - UOld[i][1]);
    if constexpr (LatSet::d == 3) {
      T res2 = std::abs(this->template getField<VELOCITY<T, LatSet::d>>().get(i)[2] - UOld[i][2]);
      res1 = res1 > res2 ? res1 : res2;
    }
    T res = res0 > res1 ? res0 : res1;
    maxres = res > maxres ? res : maxres;
    // set UOld
    UOld[i][0] = this->template getField<VELOCITY<T, LatSet::d>>().get(i)[0];
    UOld[i][1] = this->template getField<VELOCITY<T, LatSet::d>>().get(i)[1];
    if constexpr (LatSet::d == 3)
      UOld[i][2] = this->template getField<VELOCITY<T, LatSet::d>>().get(i)[2];
  }
  return maxres;
}

template <typename T, typename LatSet, typename TypePack>
T BlockLattice<T, LatSet, TypePack>::getTolRho(int shift) {
  T maxres{};
  if constexpr (LatSet::d == 2) {
#ifdef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) reduction(max : maxres)
#endif
    for (int j = shift; j < this->getNy() - shift; ++j) {
      for (int i = shift; i < this->getNx() - shift; ++i) {
        std::size_t id = j * this->getNx() + i;
        T res = std::abs(this->template getField<GenericRho>().get(id) - RhoOld[id]);
        maxres = res > maxres ? res : maxres;
        RhoOld[id] = this->template getField<GenericRho>().get(id);
      }
    }
  } else if constexpr (LatSet::d == 3) {
  std::size_t NxNy = this->getNx() * this->getNy();
#ifdef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) reduction(max : maxres)
#endif
    for (int k = shift; k < this->getNz() - shift; ++k) {
      for (int j = shift; j < this->getNy() - shift; ++j) {
        for (int i = shift; i < this->getNx() - shift; ++i) {
          std::size_t id = k * NxNy + j * this->getNx() + i;
          T res = std::abs(this->template getField<GenericRho>().get(id) - RhoOld[id]);
          maxres = res > maxres ? res : maxres;
          RhoOld[id] = this->template getField<GenericRho>().get(id);
        }
      }
    }
  }
  return maxres;
}

template <typename T, typename LatSet, typename TypePack>
T BlockLattice<T, LatSet, TypePack>::getTolU(int shift) {
  T maxres{};
  if constexpr (LatSet::d == 2) {
#ifdef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) reduction(max : maxres) 
#endif
    for (int j = shift; j < this->getNy() - shift; ++j) {
      for (int i = shift; i < this->getNx() - shift; ++i) {
        std::size_t id = j * this->getNx() + i;
        T res0 = std::abs(this->template getField<VELOCITY<T, LatSet::d>>().get(id)[0] - UOld[id][0]);
        T res1 = std::abs(this->template getField<VELOCITY<T, LatSet::d>>().get(id)[1] - UOld[id][1]);
        T res = res0 > res1 ? res0 : res1;
        maxres = res > maxres ? res : maxres;
        // set UOld
        UOld[id][0] = this->template getField<VELOCITY<T, LatSet::d>>().get(id)[0];
        UOld[id][1] = this->template getField<VELOCITY<T, LatSet::d>>().get(id)[1];
      }
    }
  } else if constexpr (LatSet::d == 3) {
    std::size_t NxNy = this->getNx() * this->getNy();
#ifdef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) reduction(max : maxres)
#endif
    for (int k = shift; k < this->getNz() - shift; ++k) {
      for (int j = shift; j < this->getNy() - shift; ++j) {
        for (int i = shift; i < this->getNx() - shift; ++i) {
          std::size_t id = k * NxNy + j * this->getNx() + i;
          T res0 = std::abs(this->template getField<VELOCITY<T, LatSet::d>>().get(id)[0] - UOld[id][0]);
          T res1 = std::abs(this->template getField<VELOCITY<T, LatSet::d>>().get(id)[1] - UOld[id][1]);
          T res2 = std::abs(this->template getField<VELOCITY<T, LatSet::d>>().get(id)[2] - UOld[id][2]);
          res1 = res1 > res2 ? res1 : res2;
          T res = res0 > res1 ? res0 : res1;
          maxres = res > maxres ? res : maxres;
          // set UOld
          UOld[id][0] = this->template getField<VELOCITY<T, LatSet::d>>().get(id)[0];
          UOld[id][1] = this->template getField<VELOCITY<T, LatSet::d>>().get(id)[1];
          UOld[id][2] = this->template getField<VELOCITY<T, LatSet::d>>().get(id)[2];
        }
      }
    }
  }
  return maxres;
}


#ifdef MPI_ENABLED



template <typename T, typename LatSet, typename TypePack>
template <typename buffer_type>
void BlockLattice<T, LatSet, TypePack>::packAverSend(
  const DistributedComm& comm, buffer_type& buffer, std::size_t offset) {
  static constexpr std::size_t SendSize = flbcomm::AverSrcNum(LatSet::d);

  const T OmegaF = this->getOmega();
  const GenericArray<T>& RhoArr = this->template getField<GenericRho>().getField(0);
  const GenericArray<Vector<T, LatSet::d>>& UArr = this->template getField<VELOCITY<T, LatSet::d>>().getField(0);

  const std::vector<std::size_t>& sends = comm.Cells;
  const std::size_t size = sends.size();
  std::size_t bufidx = offset;

  for (std::size_t i = 0; i < size; i += SendSize) {
    T averRho = getAverage<T, LatSet::d>(RhoArr, i, sends);
    Vector<T, LatSet::d> averU = getAverage<T, LatSet::d>(UArr, i, sends);

    std::array<T, LatSet::q> feq{};
    equilibrium::SecondOrder<CellType>::apply(feq, averRho, averU);

    for (unsigned int iArr = 0; iArr < LatSet::q; ++iArr) {
      T averPop = getAverage<T, LatSet::d>(this->template getField<POP<T, LatSet::q>>().getField(iArr), i, sends);
      buffer[bufidx] = RefineConverter<T>::getPopC(averPop, feq[iArr], OmegaF);
      ++bufidx;
    }
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename buffer_type>
void BlockLattice<T, LatSet, TypePack>::packIntpSend(
  const DistributedComm& comm, buffer_type& buffer, std::size_t offset) {
  static constexpr std::size_t SendSize = flbcomm::AverSrcNum(LatSet::d);

  const T OmegaC = this->getOmega();
  const GenericArray<T>& RhoArr = this->template getField<GenericRho>().getField(0);
  const GenericArray<Vector<T, LatSet::d>>& UArr = this->template getField<VELOCITY<T, LatSet::d>>().getField(0);

  const std::vector<std::size_t>& sends = comm.Cells;
  const std::size_t size = sends.size();
  std::size_t bufidx = offset;
  for (std::size_t i = 0; i < size;) {
    if constexpr (LatSet::d == 2) {
      popIntp<0>(OmegaC, sends, RhoArr, UArr, i            , buffer, bufidx); 
      popIntp<1>(OmegaC, sends, RhoArr, UArr, i += SendSize, buffer, bufidx); 
      popIntp<2>(OmegaC, sends, RhoArr, UArr, i += SendSize, buffer, bufidx); 
      popIntp<3>(OmegaC, sends, RhoArr, UArr, i += SendSize, buffer, bufidx); 
      i += SendSize;
    } else if constexpr (LatSet::d == 3) {
      popIntp<0>(OmegaC, sends, RhoArr, UArr, i            , buffer, bufidx); 
      popIntp<1>(OmegaC, sends, RhoArr, UArr, i += SendSize, buffer, bufidx); 
      popIntp<2>(OmegaC, sends, RhoArr, UArr, i += SendSize, buffer, bufidx); 
      popIntp<3>(OmegaC, sends, RhoArr, UArr, i += SendSize, buffer, bufidx); 
      popIntp<4>(OmegaC, sends, RhoArr, UArr, i += SendSize, buffer, bufidx); 
      popIntp<5>(OmegaC, sends, RhoArr, UArr, i += SendSize, buffer, bufidx); 
      popIntp<6>(OmegaC, sends, RhoArr, UArr, i += SendSize, buffer, bufidx); 
      popIntp<7>(OmegaC, sends, RhoArr, UArr, i += SendSize, buffer, bufidx); 
      i += SendSize;
    }
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename buffer_type>
void BlockLattice<T, LatSet, TypePack>::unpackCrossRecv(
  const DistributedComm& comm, const buffer_type& buffer, std::size_t offset) {
  std::size_t bufidx = offset;
  for (std::size_t id : comm.Cells) {
    flbcomm::checkCellIndex(id, this->getN(), this->getBlock().getBlockId(),
                            comm.TargetBlockId, "unpackCrossRecv");
    std::array<T*, LatSet::q> CellPop = this->template getField<POP<T, LatSet::q>>().getArray(id);
    for (unsigned int iArr = 0; iArr < LatSet::q; ++iArr) {
      *(CellPop[iArr]) = buffer[bufidx];
      ++bufidx;
    }
  }
}


template <typename T, typename LatSet, typename TypePack>
template <unsigned int D, typename buffer_type>
void BlockLattice<T, LatSet, TypePack>::popIntp(T OmegaC, const std::vector<std::size_t>& sends, 
const GenericArray<T>& RhoArr, const GenericArray<Vector<T, LatSet::d>>& UArr, std::size_t i, 
buffer_type& buffer, std::size_t& bufidx) {
  
  T averRho = getInterpolation<D, T, LatSet::d>(RhoArr, i, sends);
  Vector<T, LatSet::d> averU = getInterpolation<D, T, LatSet::d>(UArr, i, sends);

  std::array<T, LatSet::q> feq{};
  equilibrium::SecondOrder<CellType>::apply(feq, averRho, averU);

  for (unsigned int iArr = 0; iArr < LatSet::q; ++iArr) {
    T averPop = getInterpolation<D, T, LatSet::d>(this->template getField<POP<T, LatSet::q>>().getField(iArr), i, sends);
    buffer[bufidx] = RefineConverter<T>::getPopF(averPop, feq[iArr], OmegaC);
    ++bufidx;
  }
}

#endif

// manager and AMR helper implementations follow
#include "data_struct/block_lattice_manager.hh"
#include "data_struct/dynamic_block_lattice_helper.hh"
