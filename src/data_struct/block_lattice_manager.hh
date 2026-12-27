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

// block_lattice_manager.hh
// BlockLatticeManager implementation (included by block_lattice.hh)

#pragma once

#include "data_struct/block_lattice.h"
#include "lbm/equilibrium.h"
#include "parallel/plan_runner.h"

#include <algorithm>
#include <string>
#include <utility>

// BlockLatticeManager

template <typename T, typename LatSet, typename TypePack>
template <typename... FIELDPTRTYPES>
BlockLatticeManager<T, LatSet, TypePack>::BlockLatticeManager(
  BlockGeometry<T, LatSet::d>& blockgeo, AbstractConverter<T>& conv,
  FIELDPTRTYPES*... fieldptrs)
    : BlockLatticeManagerBase<T, LatSet, TypePack>(blockgeo, fieldptrs...), Conv(conv) {
  // init rho and pop
  if constexpr (BlockLatticeManagerBase<T, LatSet, TypePack>::template hasField<GenericRho>()) {
    this->template getField<GenericRho>().Init(Conv.getLatRhoInit());
  }


  // init block lattices
  BlockLats.reserve(this->BlockGeo.getBlocks().size());
  for (std::size_t i = 0; i < this->BlockGeo.getBlocks().size(); ++i) {
    BlockLats.emplace_back(this->BlockGeo.getBlock(i), Conv,
                           ExtractFieldPtrs<T, LatSet, TypePack>::getFieldPtrTuple(
                             i, this->Fields, this->FieldPtrs));
  }
  if constexpr (BlockLatticeManagerBase<T, LatSet, TypePack>::template hasField<POP<T, LatSet::q>>()) {
    ForEachBlockLattice([&](auto& blocklat) {
      auto& field = blocklat.template getField<POP<T, LatSet::q>>();
      for (unsigned int i = 0; i < LatSet::q; ++i) {
        field.getField(i).Init(Conv.getLatRhoInit() * latset::w<LatSet>(i), blocklat.getDelta_Index()[i]);
      }
    });
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename INITVALUEPACK, typename... FIELDPTRTYPES>
BlockLatticeManager<T, LatSet, TypePack>::BlockLatticeManager(
  BlockGeometry<T, LatSet::d>& blockgeo, INITVALUEPACK& initvalues,
  AbstractConverter<T>& conv, FIELDPTRTYPES*... fieldptrs)
    : BlockLatticeManagerBase<T, LatSet, TypePack>(blockgeo, initvalues, fieldptrs...),
      Conv(conv) {
  // init pop

  // init block lattices
  BlockLats.reserve(this->BlockGeo.getBlocks().size());
  for (std::size_t i = 0; i < this->BlockGeo.getBlocks().size(); ++i) {
    BlockLats.emplace_back(this->BlockGeo.getBlock(i), Conv,
                           ExtractFieldPtrs<T, LatSet, TypePack>::getFieldPtrTuple(
                             i, this->Fields, this->FieldPtrs));
  }
  if constexpr (BlockLatticeManagerBase<T, LatSet, TypePack>::template hasField<POP<T, LatSet::q>>()) {
    ForEachBlockLattice([&](auto& blocklat) {
      auto& field = blocklat.template getField<POP<T, LatSet::q>>();
      for (unsigned int i = 0; i < LatSet::q; ++i) {
        field.getField(i).Init(Conv.getLatRhoInit() * latset::w<LatSet>(i), blocklat.getDelta_Index()[i]);
      }
    });
  }
}


template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::Init() {
#ifdef __CUDACC__
  InvalidateDeviceHalo();
#endif
  BlockLats.clear();
#ifdef MPI_ENABLED
  // The coalesced-communication plans refer to blocks and communicators that
  // are about to be rebuilt.  Every index of every depth goes, not just the
  // unfiltered one: a stale filtered plan reads block slots that no longer
  // hold what it was built against.
  _dirPlans.clear();
  _fullPlans.clear();
  _allPlans.clear();
  _averPlans.clear();
  _intpPlans.clear();
#endif
  BlockLats.reserve(this->BlockGeo.getBlocks().size());
  for (std::size_t i = 0; i < this->BlockGeo.getBlocks().size(); ++i) {
    BlockLats.emplace_back(this->BlockGeo.getBlock(i), Conv,
                           ExtractFieldPtrs<T, LatSet, TypePack>::getFieldPtrTuple(
                             i, this->Fields, this->FieldPtrs));
  }
  if constexpr (BlockLatticeManagerBase<T, LatSet, TypePack>::template hasField<POP<T, LatSet::q>>()) {
    ForEachBlockLattice([&](auto& blocklat) {
      auto& field = blocklat.template getField<POP<T, LatSet::q>>();
      for (unsigned int i = 0; i < LatSet::q; ++i) {
        field.getField(i).setOffset(blocklat.getDelta_Index()[i]);
      }
    });
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename... InitValues>
void BlockLatticeManager<T, LatSet, TypePack>::Init(
  BlockGeometryHelper<T, LatSet::d>& GeoHelper,
  const std::tuple<InitValues...>& initvalues) {
  this->Fields.forEachField(
    // [&]<std::size_t index>(auto& field, std::integral_constant<std::size_t, index>) {
    [&](auto& field, auto int_const) {
      if constexpr (field.isField) {
        // field.InitAndComm(GeoHelper, std::get<index>(initvalues));
        field.InitAndComm(GeoHelper, std::get<int_const.value>(initvalues));
        // field.InitAndComm(GeoHelper, initvalues.template get<int_const.value>());
      } else {
        // field.NonFieldInit(std::get<index>(initvalues));
        field.NonFieldInit(std::get<int_const.value>(initvalues));
        // field.NonFieldInit(initvalues.template get<int_const.value>());
      }
    });
#ifdef __CUDACC__
  InvalidateDeviceHalo();
#endif
  BlockLats.clear();
#ifdef MPI_ENABLED
  // Same as the other overload: every depth, not just the unfiltered plan.
  _dirPlans.clear();
  _fullPlans.clear();
  _allPlans.clear();
  _averPlans.clear();
  _intpPlans.clear();
#endif
  BlockLats.reserve(this->BlockGeo.getBlocks().size());
  for (std::size_t i = 0; i < this->BlockGeo.getBlocks().size(); ++i) {
    BlockLats.emplace_back(this->BlockGeo.getBlock(i), Conv,
                           ExtractFieldPtrs<T, LatSet, TypePack>::getFieldPtrTuple(
                             i, this->Fields, this->FieldPtrs));
  }
  if constexpr (BlockLatticeManagerBase<T, LatSet, TypePack>::template hasField<POP<T, LatSet::q>>()) {
    ForEachBlockLattice([&](auto& blocklat) {
      auto& field = blocklat.template getField<POP<T, LatSet::q>>();
      for (unsigned int i = 0; i < LatSet::q; ++i) {
        field.getField(i).setOffset(blocklat.getDelta_Index()[i]);
      }
    });
  }
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::Stream(std::int64_t count) {
  for (auto& BLat : BlockLats) {
    if (flbcomm::isActive(count, BLat.getLevel(), getMaxLevel()))
      BLat.Stream();
  }
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::Stream() {
  for (auto& BLat : BlockLats) {BLat.Stream();}
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, typename FieldType>
void BlockLatticeManager<T, LatSet, TypePack>::ApplyCellDynamics(
  std::int64_t count, const BlockFieldManager<FieldType, T, LatSet::d>& BFM) {
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (std::size_t i = 0; i < BlockLats.size(); ++i) {
    if (flbcomm::isActive(count, BlockLats[i].getLevel(), getMaxLevel())) {
      BlockLats[i]
        .template ApplyCellDynamics<CELLDYNAMICS, typename FieldType::array_type>(
          BFM.getBlockField(i).getField(0));
    }
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, typename FieldType>
void BlockLatticeManager<T, LatSet, TypePack>::ApplyCellDynamics(
  const BlockFieldManager<FieldType, T, LatSet::d>& BFM) {
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
// #pragma omp parallel for proc_bind(spread) num_threads(Thread_Num)
#endif
  for (std::size_t i = 0; i < BlockLats.size(); ++i) {
      BlockLats[i].template ApplyCellDynamics<CELLDYNAMICS, typename FieldType::array_type>(
          BFM.getBlockField(i).getField(0));
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS>
void BlockLatticeManager<T, LatSet, TypePack>::ApplyCellDynamics(std::int64_t count) {
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (std::size_t i = 0; i < BlockLats.size(); ++i) {
    if (flbcomm::isActive(count, BlockLats[i].getLevel(), getMaxLevel())) {
      BlockLats[i].template ApplyCellDynamics<CELLDYNAMICS>();
    }
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS>
void BlockLatticeManager<T, LatSet, TypePack>::ApplyCellDynamics() {
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (std::size_t i = 0; i < BlockLats.size(); ++i) {
      BlockLats[i].template ApplyCellDynamics<CELLDYNAMICS>();
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS>
void BlockLatticeManager<T, LatSet, TypePack>::ApplyCellDynamics(
  std::int64_t count, const GenericvectorManager<std::size_t>& blockids) {
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (std::size_t i = 0; i < BlockLats.size(); ++i) {
    if (flbcomm::isActive(count, BlockLats[i].getLevel(), getMaxLevel())) {
      BlockLats[i].template ApplyCellDynamics<CELLDYNAMICS>(blockids.getvector(i));
    }
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS>
void BlockLatticeManager<T, LatSet, TypePack>::ApplyCellDynamics(
  const GenericvectorManager<std::size_t>& blockids) {
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (std::size_t i = 0; i < BlockLats.size(); ++i) {
      BlockLats[i].template ApplyCellDynamics<CELLDYNAMICS>(blockids.getvector(i));
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename DYNAMICS, typename elementType>
void BlockLatticeManager<T, LatSet, TypePack>::ApplyDynamics(
  std::int64_t count, const GenericvectorManager<elementType>& blockids) {
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (std::size_t i = 0; i < BlockLats.size(); ++i) {
    if (flbcomm::isActive(count, BlockLats[i].getLevel(), getMaxLevel())) {
      BlockLats[i].template ApplyDynamics<DYNAMICS, elementType>(blockids.getvector(i));
    }
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename DYNAMICS, typename elementType>
void BlockLatticeManager<T, LatSet, TypePack>::ApplyDynamics(
  const GenericvectorManager<elementType>& blockids) {
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (std::size_t i = 0; i < BlockLats.size(); ++i) {
      BlockLats[i].template ApplyDynamics<DYNAMICS, elementType>(blockids.getvector(i));
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, flbgeo::CellPhase Phase, typename FieldType>
void BlockLatticeManager<T, LatSet, TypePack>::ApplyOwnedCellDynamics(
  std::int64_t count, const BlockFieldManager<FieldType, T, LatSet::d>& BFM) {
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (std::size_t i = 0; i < BlockLats.size(); ++i) {
    if (flbcomm::isActive(count, BlockLats[i].getLevel(), getMaxLevel())) {
      BlockLats[i]
        .template ApplyOwnedCellDynamics<CELLDYNAMICS, typename FieldType::array_type, Phase>(
          BFM.getBlockField(i).getField(0));
    }
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, flbgeo::CellPhase Phase, typename FieldType>
void BlockLatticeManager<T, LatSet, TypePack>::ApplyOwnedCellDynamics(
const BlockFieldManager<FieldType, T, LatSet::d>& BFM) {
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (std::size_t i = 0; i < BlockLats.size(); ++i) {
      BlockLats[i].template ApplyOwnedCellDynamics<CELLDYNAMICS, typename FieldType::array_type, Phase>(
          BFM.getBlockField(i).getField(0));
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, flbgeo::CellPhase Phase>
void BlockLatticeManager<T, LatSet, TypePack>::ApplyOwnedCellDynamics(
  std::int64_t count) {
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (std::size_t i = 0; i < BlockLats.size(); ++i) {
    if (flbcomm::isActive(count, BlockLats[i].getLevel(), getMaxLevel())) {
      BlockLats[i].template ApplyOwnedCellDynamics<CELLDYNAMICS, Phase>();
    }
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, flbgeo::CellPhase Phase>
void BlockLatticeManager<T, LatSet, TypePack>::ApplyOwnedCellDynamics() {
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (std::size_t i = 0; i < BlockLats.size(); ++i) {
      BlockLats[i].template ApplyOwnedCellDynamics<CELLDYNAMICS, Phase>();
  }
}

#ifdef __CUDACC__

// The CUDA path drives a single device block: the entry points below address
// BlockLats[0] only, so a larger decomposition would upload every block's POP
// but advance just the first one.  Refuse it rather than finish a run whose
// result silently covers one block.
inline void RequireSingleCudaBlock(std::size_t blockNum) {
  if (blockNum > 1) {
    std::cerr << "[cuda] block_num > 1 is not supported on the GPU path; "
                 "set block_num = 1.\n";
    std::exit(1);
  }
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::CuDevStream(){
  RequireSingleCudaBlock(BlockLats.size());
  BlockLats[0].CuDevStream();
  // for (auto& BLat : BlockLats) {
  //   BLat.CuDevStream();
  // }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, typename CELLTYPE, typename FieldType>
void BlockLatticeManager<T, LatSet, TypePack>::CuDevApplyCellDynamics(BlockFieldManager<FieldType, T, LatSet::d>& BFM){
  RequireSingleCudaBlock(BlockLats.size());
  BlockLats[0].template CuDevApplyCellDynamics<CELLDYNAMICS, CELLTYPE, typename FieldType::array_type>(
          BFM.getBlockField(0).getField(0));
  // for (std::size_t i = 0; i < BlockLats.size(); ++i) {
  //     BlockLats[i].template CuDevApplyCellDynamics<CELLDYNAMICS, CELLTYPE, typename FieldType::array_type>(
  //         BFM.getBlockField(i).getField(0));
  // }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, typename CELLTYPE>
void BlockLatticeManager<T, LatSet, TypePack>::CuDevApplyCellDynamics(){
  RequireSingleCudaBlock(BlockLats.size());
  BlockLats[0].template CuDevApplyCellDynamics<CELLDYNAMICS, CELLTYPE>();
  // for (std::size_t i = 0; i < BlockLats.size(); ++i) {
  //   BlockLats[i].template CuDevApplyCellDynamics<CELLDYNAMICS, CELLTYPE>();
  // }
}

// Host-staged reference: only POP crosses the device boundary; rotation state
// travels with copyToHost()/copyToDevice().
template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, typename CELLTYPE, typename FieldType>
void BlockLatticeManager<T, LatSet, TypePack>::CuDevHostStagedStep(
  BlockFieldManager<FieldType, T, LatSet::d>& BFM) {
  if (BFM.getBlockFields().size() != BlockLats.size()) {
    std::cerr << "[cuda] CuDevHostStagedStep: field manager has "
              << BFM.getBlockFields().size() << " blocks, lattice has "
              << BlockLats.size() << std::endl;
    std::exit(1);
  }
  for (std::size_t i = 0; i < BlockLats.size(); ++i) {
    BlockLats[i].template CuDevApplyCellDynamics<CELLDYNAMICS, CELLTYPE>(
      BFM.getBlockField(static_cast<int>(i)).getField(0));
    BlockLats[i].CuDevStream();
  }
  cudaError_t sync = cudaDeviceSynchronize();
  if (sync != cudaSuccess) {
    std::cerr << "[cuda] CuDevHostStagedStep: " << cudaGetErrorString(sync)
              << std::endl;
    std::exit(1);
  }
  for (auto& blocklat : BlockLats) {
    blocklat.template getField<POP<T, LatSet::q>>().copyToHost();
  }
  NormalFullCommunicate();
  for (auto& blocklat : BlockLats) {
    blocklat.template getField<POP<T, LatSet::q>>().copyToDevice();
  }
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::InvalidateDeviceHalo() {
  if (_devHaloPairs) cuda_free(_devHaloPairs);
  _devHaloPairs = nullptr;
  _devHaloPairCount = 0;
  if (_devBlockLats) cuda_free(_devBlockLats);
  _devBlockLats = nullptr;
  _devBlockLatCount = 0;
  _devHaloGeneration = 0;
  _devHaloValid = false;
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::EnsureDeviceHalo() {
  const std::uint64_t generation = this->BlockGeo.getGeometryGeneration();
  if (_devHaloValid && _devHaloGeneration == generation) return;
  InvalidateDeviceHalo();

  std::vector<typename BLOCKLATTICE::cudev_BlockLattice*> blocklats;
  blocklats.reserve(BlockLats.size());
  for (BlockLattice<T, LatSet, ALLFIELDS>& bl : BlockLats) {
    blocklats.push_back(bl.get_devObj());
  }
  _devBlockLatCount = blocklats.size();
  if (_devBlockLatCount) {
    _devBlockLats = cuda_malloc<typename BLOCKLATTICE::cudev_BlockLattice*>(_devBlockLatCount);
    host_to_device(_devBlockLats, blocklats.data(), _devBlockLatCount);
  }

  std::vector<DevHaloPair> pairs;
  for (std::size_t bi = 0; bi < BlockLats.size(); ++bi) {
    BlockLattice<T, LatSet, ALLFIELDS>& bl = BlockLats[bi];
    for (const SharedComm& comm : bl.getBlock().getCommunicator().Comm.Comms) {
      const std::size_t srcIdx = this->BlockGeo.findBlockIndex(comm.SendBlockId);
      typename BLOCKLATTICE::cudev_BlockLattice* src = BlockLats[srcIdx].get_devObj();
      typename BLOCKLATTICE::cudev_BlockLattice* dst = bl.get_devObj();
      const std::size_t pairCount = comm.SendRecvCells.size() / 2;
      for (std::size_t i = 0; i < pairCount; ++i) {
        pairs.push_back(DevHaloPair{src, dst, comm.SendRecvCells[2 * i],
                                    comm.SendRecvCells[2 * i + 1]});
      }
    }
  }
  _devHaloPairCount = pairs.size();
  if (_devHaloPairCount) {
    _devHaloPairs = cuda_malloc<DevHaloPair>(_devHaloPairCount);
    host_to_device(_devHaloPairs, pairs.data(), _devHaloPairCount);
  }
  _devHaloGeneration = generation;
  _devHaloValid = true;
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::CuDevLocalFullCommunicate() {
  EnsureDeviceHalo();
  if (_devHaloPairCount == 0) return;
  const std::size_t pairs = _devHaloPairCount;
  const unsigned int threads = 128;
  // The crossover is bracketed, not measured: 1536 pairs (2-D 512x256, 4
  // blocks) is faster with one direction per thread, 32768 pairs (3-D 128^3,
  // 2 blocks) with q.  Nothing in between was measured.
  constexpr std::size_t qPerThreadFrom = 8192;
  if (pairs >= qPerThreadFrom) {
    const unsigned int blocks = static_cast<unsigned int>((pairs + threads - 1) / threads);
    CuDevCopyHaloPairKernel<T, LatSet, typename BLOCKLATTICE::cudev_TypePack, DevHaloPair,
                            LatSet::q>
      <<<blocks, threads>>>(_devHaloPairs, pairs);
  } else {
    const std::size_t total = pairs * LatSet::q;
    const unsigned int blocks = static_cast<unsigned int>((total + threads - 1) / threads);
    CuDevCopyHaloPairKernel<T, LatSet, typename BLOCKLATTICE::cudev_TypePack, DevHaloPair, 1>
      <<<blocks, threads>>>(_devHaloPairs, pairs);
  }
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, typename CELLTYPE, typename FieldType>
void BlockLatticeManager<T, LatSet, TypePack>::CuDevMultiBlockStep(
  BlockFieldManager<FieldType, T, LatSet::d>& BFM) {
  if (BFM.getBlockFields().size() != BlockLats.size()) {
    std::cerr << "[cuda] CuDevMultiBlockStep: field manager has "
              << BFM.getBlockFields().size() << " blocks, lattice has "
              << BlockLats.size() << std::endl;
    std::exit(1);
  }
  if (BlockLats.empty()) return;
  EnsureDeviceHalo();
  for (std::size_t i = 0; i < BlockLats.size(); ++i) {
    BlockLats[i].template CuDevApplyCellDynamics<CELLDYNAMICS, CELLTYPE>(
      BFM.getBlockField(static_cast<int>(i)).getField(0));
  }
  // one launch rotates every block, then the fused halo
  const std::size_t rotTotal = _devBlockLatCount * LatSet::q;
  const unsigned int rotThreads = 128;
  CuDevStreamAllKernel<T, LatSet, typename BLOCKLATTICE::cudev_TypePack>
    <<<static_cast<unsigned int>((rotTotal + rotThreads - 1) / rotThreads), rotThreads>>>(
      _devBlockLats, _devBlockLatCount);
  CuDevLocalFullCommunicate();
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, typename CELLTYPE, typename FieldType>
void BlockLatticeManager<T, LatSet, TypePack>::CuDevMultiBlockApplyCellDynamics(
  BlockFieldManager<FieldType, T, LatSet::d>& BFM) {
  if (BFM.getBlockFields().size() != BlockLats.size()) {
    std::cerr << "[cuda] CuDevMultiBlockApplyCellDynamics: field manager has "
              << BFM.getBlockFields().size() << " blocks, lattice has "
              << BlockLats.size() << std::endl;
    std::exit(1);
  }
  for (std::size_t i = 0; i < BlockLats.size(); ++i) {
    BlockLats[i].template CuDevApplyCellDynamics<CELLDYNAMICS, CELLTYPE>(
      BFM.getBlockField(static_cast<int>(i)).getField(0));
  }
}

#endif

#ifdef MPI_ENABLED

template <typename T, typename LatSet, typename TypePack>
flbcomm::CommPlan<typename BlockLatticeManager<T, LatSet, TypePack>::buffer_type>&
BlockLatticeManager<T, LatSet, TypePack>::planFor(flbcomm::CommMode Mode,
                                                  std::size_t depth) {
  std::vector<flbcomm::CommPlan<buffer_type>>& plans =
    Mode == flbcomm::CommMode::Partial ? _dirPlans
    : Mode == flbcomm::CommMode::Full  ? _fullPlans
                                       : _allPlans;
  const std::size_t maxDepth = static_cast<std::size_t>(this->getMaxLevel());
  if (depth > maxDepth) depth = maxDepth;
  if (plans.size() <= depth) plans.resize(depth + 1);
  flbcomm::CommPlan<buffer_type>& plan = plans[depth];
  if (!plan.Ready) {
    if (Mode == flbcomm::CommMode::Partial) {
      initDirPlan(depth);
    } else {
      initFullPlan(Mode == flbcomm::CommMode::All, depth);
    }
  }
  checkPlanGeneration(plan);
  return plan;
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::MPIAverageCommunicate() {
  runCrossPlan(flbcomm::CrossMode::Aver,
               static_cast<std::size_t>(getMaxLevel()));
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::MPIInterpolateCommunicate() {
  runCrossPlan(flbcomm::CrossMode::Intp,
               static_cast<std::size_t>(getMaxLevel()));
}


template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::MPIAverageCommunicate(std::int64_t count) {
  runCrossPlan(flbcomm::CrossMode::Aver,
               flbcomm::activeDepth(count, static_cast<std::size_t>(getMaxLevel())));
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::MPIInterpolateCommunicate(std::int64_t count) {
  runCrossPlan(flbcomm::CrossMode::Intp,
               flbcomm::activeDepth(count, static_cast<std::size_t>(getMaxLevel())));
}

#endif

#ifdef MPI_ENABLED
// Build the coalesced plan for the plain Partial exchange: one message per peer,
// refs sorted by (target rank, Order).  Dir links carry an Order derived from
// the receiver's block ids and link kind/index; both ends derive it from the
// same receiver-based enumeration.  The group tag is a constant per exchange,
// so it no longer depends on a global link counter.
template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::initDirPlan(std::size_t depth) {
  flbcomm::CommPlan<buffer_type>& plan = _dirPlans[depth];
  const std::string owner =
    "BlockLatticeManager dir plan depth=" + std::to_string(depth);
  flbcomm::buildPlan<buffer_type>(
    BlockLats.size(), static_cast<std::size_t>(getMaxLevel()), depth,
    this->BlockGeo.getGeometryGeneration(),
    [&](std::size_t bi) { return BlockLats[bi].getLevel(); },
    [&](std::size_t bi, bool send, std::vector<flbcomm::CommRef>& refs) {
      const std::vector<DistributedComm>& comms =
        send ? BlockLats[bi].getBlock().getCommunicator().DirSends
             : BlockLats[bi].getBlock().getCommunicator().DirRecvs;
      for (std::size_t ci = 0; ci < comms.size(); ++ci) {
        refs.push_back(flbcomm::CommRef{
          bi, ci, 0, comms[ci].TargetRank, flbcomm::DirTag, comms[ci].Order,
          send ? BlockLats[bi].normalSendSize(ci)
               : BlockLats[bi].normalRecvSize(ci)});
      }
    },
    plan, owner.c_str());
}

// Build the coalesced plan for NormalFullCommunicate() (all == false) or
// NormalAllCommunicate() (all == true).  One message per peer; the refs are
// keyed by (receiver block, sender block), which is the same pair on both
// sides and unique per link.  The group tag is a constant per exchange (FullTag
// or AllTag), so it does not depend on block ids or a link counter.
template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::initFullPlan(bool all, std::size_t depth) {
  flbcomm::CommPlan<buffer_type>& plan = all ? _allPlans[depth] : _fullPlans[depth];
  const std::string owner =
    std::string(all ? "BlockLatticeManager all plan depth="
                    : "BlockLatticeManager full plan depth=") +
    std::to_string(depth);
  flbcomm::buildPlan<buffer_type>(
    BlockLats.size(), static_cast<std::size_t>(getMaxLevel()), depth,
    this->BlockGeo.getGeometryGeneration(),
    [&](std::size_t bi) { return BlockLats[bi].getLevel(); },
    [&](std::size_t bi, bool send, std::vector<flbcomm::CommRef>& refs) {
      const std::vector<DistributedComm>& comms =
        all ? (send ? BlockLats[bi].getBlock().getCommunicator().AllMPIComm.Sends
                    : BlockLats[bi].getBlock().getCommunicator().AllMPIComm.Recvs)
            : (send ? BlockLats[bi].getBlock().getCommunicator().MPIComm.Sends
                    : BlockLats[bi].getBlock().getCommunicator().MPIComm.Recvs);
      const int self = BlockLats[bi].getBlock().getBlockId();
      const int tag = all ? flbcomm::AllTag : flbcomm::FullTag;
      for (std::size_t ci = 0; ci < comms.size(); ++ci) {
        const int peerBlock = comms[ci].TargetBlockId;
        const int receiver = send ? peerBlock : self;
        const int sender = send ? self : peerBlock;
        refs.push_back(flbcomm::CommRef{
          bi, ci, 0, comms[ci].TargetRank, tag,
          flbcomm::LinkKey{receiver, sender, 0, 0},
          send ? BlockLats[bi].fullSendSize(ci, all)
               : BlockLats[bi].fullRecvSize(ci, all)});
      }
    },
    plan, owner.c_str());
}

// Cross-level plans.  One message per peer; the refs are keyed by the
// (receiver block, sender block) pair and each exchange uses a fixed tag.  The
// send and receive sides are filtered independently because Aver sends from a
// block one level finer than its neighbour and Intp the other way round.
template <typename T, typename LatSet, typename TypePack>
const std::vector<DistributedComm>&
BlockLatticeManager<T, LatSet, TypePack>::crossComms(flbcomm::CrossMode mode,
                                                     std::size_t block, bool send) {
  const auto& comm = BlockLats[block].getBlock().getCommunicator();
  if (flbcomm::crossIsAver(mode)) {
    return send ? comm.MPIComm.AverSends : comm.MPIComm.AverRecvs;
  }
  return send ? comm.MPIComm.IntpSends : comm.MPIComm.IntpRecvs;
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::initCrossPlan(flbcomm::CrossMode mode,
                                                            std::size_t depth) {
  const bool aver = flbcomm::crossIsAver(mode);
  std::vector<flbcomm::CommPlan<buffer_type>>& plans = aver ? _averPlans : _intpPlans;
  flbcomm::CommPlan<buffer_type>& plan = plans[depth];
  const std::size_t maxLevel = static_cast<std::size_t>(getMaxLevel());
  const int tag = flbcomm::crossTag(mode);
  const std::string owner =
    std::string(aver ? "BlockLatticeManager aver plan depth="
                     : "BlockLatticeManager intp plan depth=") +
    std::to_string(depth);
  flbcomm::buildPlan<buffer_type>(
    BlockLats.size(),
    this->BlockGeo.getGeometryGeneration(),
    [&](std::size_t bi, bool send) {
      const int deLevel = static_cast<int>(maxLevel - BlockLats[bi].getLevel());
      if (aver) {
        return send ? (deLevel + 1 <= static_cast<int>(depth) &&
                       BlockLats[bi].getLevel() != 0)
                    : (deLevel <= static_cast<int>(depth));
      }
      return send ? (deLevel - 1 <= static_cast<int>(depth) && deLevel != 0)
                  : (deLevel <= static_cast<int>(depth));
    },
    [&](std::size_t bi, bool send, std::vector<flbcomm::CommRef>& refs) {
      const std::vector<DistributedComm>& comms = crossComms(mode, bi, send);
      const int self = BlockLats[bi].getBlock().getBlockId();
      for (std::size_t ci = 0; ci < comms.size(); ++ci) {
        const int peerBlock = comms[ci].TargetBlockId;
        const int receiver = send ? peerBlock : self;
        const int sender = send ? self : peerBlock;
        refs.push_back(flbcomm::CommRef{
          bi, ci, 0, comms[ci].TargetRank, tag,
          flbcomm::LinkKey{receiver, sender, 0, 0},
          send ? BlockLats[bi].crossSendSize(comms[ci])
               : BlockLats[bi].crossRecvSize(comms[ci])});
      }
    },
    plan, owner.c_str());
}

template <typename T, typename LatSet, typename TypePack>
flbcomm::CommPlan<typename BlockLatticeManager<T, LatSet, TypePack>::buffer_type>&
BlockLatticeManager<T, LatSet, TypePack>::crossPlanFor(flbcomm::CrossMode mode,
                                                       std::size_t depth) {
  const bool aver = flbcomm::crossIsAver(mode);
  std::vector<flbcomm::CommPlan<buffer_type>>& plans = aver ? _averPlans : _intpPlans;
  const std::size_t maxDepth = static_cast<std::size_t>(getMaxLevel());
  if (depth > maxDepth) depth = maxDepth;
  if (plans.size() <= depth) plans.resize(depth + 1);
  flbcomm::CommPlan<buffer_type>& plan = plans[depth];
  if (!plan.Ready) initCrossPlan(mode, depth);
  checkPlanGeneration(plan);
  return plan;
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::runCrossPlan(flbcomm::CrossMode mode,
                                                            std::size_t depth) {
  flbcomm::CommPlan<buffer_type>& plan = crossPlanFor(mode, depth);
  const bool aver = flbcomm::crossIsAver(mode);
  flbcomm::runPlan(
    plan,
    [&](const flbcomm::CommRef& r, buffer_type& buffer, std::size_t offset) {
      const auto& comms = crossComms(mode, r.Block, true);
      if (aver) {
        BlockLats[r.Block].packAverSend(comms[r.Comm], buffer, offset);
      } else {
        BlockLats[r.Block].packIntpSend(comms[r.Comm], buffer, offset);
      }
    },
    [&](const flbcomm::CommRef& r, const buffer_type& buffer, std::size_t offset) {
      const auto& comms = crossComms(mode, r.Block, false);
      BlockLats[r.Block].unpackCrossRecv(comms[r.Comm], buffer, offset);
    });
}

// Post a plan: start the receives, pack each ref into its peer's buffer, start
// the sends.  Mode only selects the packers.
template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::postPlanExchange(
  flbcomm::CommPlan<buffer_type>& plan, flbcomm::CommMode Mode) {
  flbcomm::postPlan(
    plan,
    [&](const flbcomm::CommRef& r, buffer_type& buffer, std::size_t offset) {
      if (Mode == flbcomm::CommMode::Partial) {
        BlockLats[r.Block].packNormalSend(r.Comm, buffer, offset);
      } else {
        BlockLats[r.Block].packFullSend(r.Comm, buffer, offset,
                                        Mode == flbcomm::CommMode::All);
      }
    });
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::finishPlanExchange(
  flbcomm::CommPlan<buffer_type>& plan, flbcomm::CommMode Mode) {
  flbcomm::finishRecvs(
    plan,
    [&](const flbcomm::CommRef& r, const buffer_type& buffer, std::size_t offset) {
      if (Mode == flbcomm::CommMode::Partial) {
        BlockLats[r.Block].unpackNormalRecv(r.Comm, buffer, offset);
      } else {
        BlockLats[r.Block].unpackFullRecv(r.Comm, buffer, offset,
                                          Mode == flbcomm::CommMode::All);
      }
    });
}

#endif

template <typename T, typename LatSet, typename TypePack>
template <flbcomm::CommMode Mode>
bool BlockLatticeManager<T, LatSet, TypePack>::hasSameLevelExchange(
  std::int64_t count) const {
  for (const BLOCKLATTICE& BLat : BlockLats) {
    if (!flbcomm::isActive(count, BLat.getLevel(), getMaxLevel())) continue;
    const auto& comm = BLat.getBlock().getCommunicator();
    if constexpr (Mode == flbcomm::CommMode::Partial) {
      if (!comm.Comm.Comms.empty()) return true;
#ifdef MPI_ENABLED
      if (!comm.DirSends.empty() || !comm.DirRecvs.empty()) return true;
#endif
    } else if constexpr (Mode == flbcomm::CommMode::Full) {
      if (!comm.Comm.Comms.empty()) return true;
#ifdef MPI_ENABLED
      if (!comm.MPIComm.Sends.empty() || !comm.MPIComm.Recvs.empty()) return true;
#endif
    } else {
      if (!comm.AllComm.Comms.empty()) return true;
#ifdef MPI_ENABLED
      if (!comm.AllMPIComm.Sends.empty() || !comm.AllMPIComm.Recvs.empty()) return true;
#endif
    }
  }
  return false;
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, flbcomm::CommMode Mode, typename FieldType>
void BlockLatticeManager<T, LatSet, TypePack>::ApplyCellDynamicsWithHiddenComm(
  const BlockFieldManager<FieldType, T, LatSet::d>& BFM) {
  ApplyCellDynamicsWithHiddenComm<CELLDYNAMICS, Mode>(0, BFM);
}

template <typename T, typename LatSet, typename TypePack>
template <typename CELLDYNAMICS, flbcomm::CommMode Mode, typename FieldType>
void BlockLatticeManager<T, LatSet, TypePack>::ApplyCellDynamicsWithHiddenComm(
  std::int64_t count, const BlockFieldManager<FieldType, T, LatSet::d>& BFM) {
  const std::size_t maxLevel = static_cast<std::size_t>(this->getMaxLevel());
  const int numBlocks = static_cast<int>(BlockLats.size());
  const auto active = [&](int i) {
    return flbcomm::isActive(count, BlockLats[i].getLevel(), this->getMaxLevel());
  };
  const auto refreshShared = [&](int i) {
    BLOCKLATTICE& BLat = BlockLats[i];
    if constexpr (Mode == flbcomm::CommMode::Partial) {
      normalCommunicate(BLat);
    } else if constexpr (Mode == flbcomm::CommMode::Full) {
      normalFullCommunicate(BLat);
    } else {
      normalAllCommunicate(BLat);
    }
  };
  if constexpr (Mode == flbcomm::CommMode::Partial) {
    if (this->getMaxLevel() > 0) {
      std::cerr << "[hidden comm] Partial is not supported on refined blocks; "
                   "use CommMode::Full or CommMode::All.\n";
      std::exit(1);
    }
    ensurePartialDirections();
  }
  // No same-level exchange to hide (single block or no neighbour): use the
  // plain collision path, which also keeps SingleBlock_OMP cell parallelism.
  // Build the plan first: plan verification is collective across ranks, so
  // every rank must enter it for the same depth even if it has no active link.
#ifdef MPI_ENABLED
  const std::size_t depth = flbcomm::activeDepth(count, maxLevel);
  flbcomm::CommPlan<buffer_type>& planRef = planFor(Mode, depth);
  constexpr bool All = (Mode == flbcomm::CommMode::All);
#endif
  bool planHasLinks = false;
#ifdef MPI_ENABLED
  planHasLinks = !planRef.Send.empty() || !planRef.Recv.empty();
#endif
  if (!planHasLinks && !this->template hasSameLevelExchange<Mode>(count)) {
    ApplyCellDynamics<CELLDYNAMICS, FieldType>(count, BFM);
    return;
  }

#ifdef MPI_ENABLED
  // --- 1. collide the base slab a same-level exchange can send ---
  // Every active block does this before any halo is touched, so the values
  // packed below are post-collision values of the neighbour's send slab.
#if defined(_OPENMP) && !defined(_HIDDEN_PROFILE) && !defined(SingleBlock_OMP)
#pragma omp parallel for num_threads(Thread_Num) schedule(static)
#endif
  for (int i = 0; i < numBlocks; ++i) {
    if (!active(i)) continue;
    BlockLats[i].template ApplyCellDynamicsWithHiddenCommFirst<CELLDYNAMICS,
      typename FieldType::array_type>(BFM.getBlockField(i).getField(0));
  }

  // --- 1b. start receives, then pack and start this rank's sends ---
#ifdef _HIDDEN_PROFILE
  const double _r0 = MPI_Wtime();
#endif
  flbcomm::startRecvs(planRef);
#ifdef _HIDDEN_PROFILE
  g_hiddenCommProfile.recv += MPI_Wtime() - _r0;
  const double _p0 = MPI_Wtime();
#endif
  flbcomm::postSends(
    planRef,
    [&](const flbcomm::CommRef& r, buffer_type& buffer, std::size_t offset) {
      if constexpr (Mode == flbcomm::CommMode::Partial) {
        BlockLats[r.Block].packNormalSend(r.Comm, buffer, offset);
      } else {
        BlockLats[r.Block].packFullSend(r.Comm, buffer, offset, All);
      }
    });
#ifdef _HIDDEN_PROFILE
  g_hiddenCommProfile.send += MPI_Wtime() - _p0;
#endif

  // --- 2. collide the remaining cells ---
  // The overlap is still stale here, exactly as with a normal communicate.
#if defined(_OPENMP) && !defined(_HIDDEN_PROFILE) && !defined(SingleBlock_OMP)
#pragma omp parallel for num_threads(Thread_Num) schedule(static)
#endif
  for (int i = 0; i < numBlocks; ++i) {
    if (!active(i)) continue;
    BlockLats[i].template ApplyCellDynamicsWithHiddenCommLast<CELLDYNAMICS, Mode,
      typename FieldType::array_type>(BFM.getBlockField(i).getField(0),
                                      maxLevel > 0);
  }
#else
  // No messages to overlap: one collision pass, then the local halo copy.
  // Full skips the receive cells the copy overwrites.
#if defined(_OPENMP) && !defined(SingleBlock_OMP)
#pragma omp parallel for num_threads(Thread_Num) schedule(static)
#endif
  for (int i = 0; i < numBlocks; ++i) {
    if (!active(i)) continue;
    if constexpr (Mode == flbcomm::CommMode::Partial) {
      BlockLats[i].template ApplyCellDynamics<CELLDYNAMICS,
        typename FieldType::array_type>(BFM.getBlockField(i).getField(0));
    } else {
      BlockLats[i].template ApplyCellDynamicsWithHiddenCommLocal<CELLDYNAMICS,
        typename FieldType::array_type>(BFM.getBlockField(i).getField(0),
                                        maxLevel > 0);
    }
  }
#endif

  // --- 3a. refresh same-rank neighbours while remote sends are in flight ---
#ifdef _HIDDEN_PROFILE
  const double _h0 = MPI_Wtime();
#endif
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (int i = 0; i < numBlocks; ++i) {
    if (!active(i)) continue;
    refreshShared(i);
  }
#ifdef _HIDDEN_PROFILE
  g_hiddenCommProfile.shared += MPI_Wtime() - _h0;
#endif

#ifdef MPI_ENABLED
  // --- 3b. wait/unpack remote receives, then wait for sends ---
  // The send buffers are only reused by the next step, so waiting for the
  // sends last overlaps their completion with the receive side.
#ifdef _HIDDEN_PROFILE
  const double _s0 = MPI_Wtime();
#endif
  flbcomm::finishRecvs(
    planRef,
    [&](const flbcomm::CommRef& r, const buffer_type& buffer, std::size_t offset) {
      if constexpr (Mode == flbcomm::CommMode::Partial) {
        BlockLats[r.Block].unpackNormalRecv(r.Comm, buffer, offset);
      } else {
        BlockLats[r.Block].unpackFullRecv(r.Comm, buffer, offset, All);
      }
    });
#ifdef _HIDDEN_PROFILE
  g_hiddenCommProfile.set += MPI_Wtime() - _s0;
  const double _w0 = MPI_Wtime();
#endif
  flbcomm::waitSends(planRef);
#ifdef _HIDDEN_PROFILE
  g_hiddenCommProfile.waitall += MPI_Wtime() - _w0;
  g_hiddenCommProfile.sendRequests += static_cast<long>(planRef.Send.size());
  ++g_hiddenCommProfile.calls;
#endif
#endif
}

// Experimental Partial only: materialize every block's direction tables before
// the exchange packs/unpacks them (the plan runner may parallelise groups).
template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::ensurePartialDirections() {
  for (auto& blocklat : BlockLats) (void)blocklat.getCommDirection();
}

template <typename T, typename LatSet, typename TypePack>
template <flbcomm::CommMode Mode>
void BlockLatticeManager<T, LatSet, TypePack>::normalCommunicateOverlapped(
  std::size_t depth) {
  if constexpr (Mode == flbcomm::CommMode::Partial) {
    ensurePartialDirections();
  }
#ifdef MPI_ENABLED
  flbcomm::CommPlan<buffer_type>& plan = planFor(Mode, depth);
  postPlanExchange(plan, Mode);
#endif
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (int i = 0; i < static_cast<int>(BlockLats.size()); ++i) {
    BLOCKLATTICE& BLat = BlockLats[i];
    const std::size_t deLevel =
      static_cast<std::size_t>(getMaxLevel() - BLat.getLevel());
    if (deLevel > depth) continue;
    if constexpr (Mode == flbcomm::CommMode::Partial) {
      normalCommunicate(BLat);
    } else if constexpr (Mode == flbcomm::CommMode::Full) {
      normalFullCommunicate(BLat);
    } else {
      normalAllCommunicate(BLat);
    }
  }
#ifdef MPI_ENABLED
  finishPlanExchange(plan, Mode);
  flbcomm::waitSends(plan);
#endif
}

// Experimental Partial exchange: refresh only the populations in the
// flbexperimental::getCommPopDir() direction subset of the first halo layer.
// This is not a complete ghost exchange; use NormalFullCommunicate() or
// NormalAllCommunicate() for the supported ghost contract.  The direction
// tables are materialized lazily, so Full/All never pay for the classification.
template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::NormalCommunicate() {
  normalCommunicateOverlapped<flbcomm::CommMode::Partial>(
    static_cast<std::size_t>(getMaxLevel()));
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::NormalCommunicate(std::int64_t count) {
  normalCommunicateOverlapped<flbcomm::CommMode::Partial>(
    flbcomm::activeDepth(count, static_cast<std::size_t>(getMaxLevel())));
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::NormalFullCommunicate() {
  normalCommunicateOverlapped<flbcomm::CommMode::Full>(
    static_cast<std::size_t>(getMaxLevel()));
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::NormalFullCommunicate(std::int64_t count) {
  normalCommunicateOverlapped<flbcomm::CommMode::Full>(
    flbcomm::activeDepth(count, static_cast<std::size_t>(getMaxLevel())));
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::NormalAllCommunicate() {
  normalCommunicateOverlapped<flbcomm::CommMode::All>(
    static_cast<std::size_t>(getMaxLevel()));
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::NormalAllCommunicate(std::int64_t count) {
  normalCommunicateOverlapped<flbcomm::CommMode::All>(
    flbcomm::activeDepth(count, static_cast<std::size_t>(getMaxLevel())));
}


template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::AverageCommunicate() {
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (auto& BLat : BlockLats) {
    averCommunicate(BLat, BLat.getBlock().getCommunicator().Comm.AverComm);
  }
#ifdef MPI_ENABLED
  MPIAverageCommunicate();
#endif
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::AverageCommunicate(std::int64_t count) {
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (auto& BLat : BlockLats) {
    if (flbcomm::isActive(count, BLat.getLevel(), getMaxLevel())) {
      averCommunicate(BLat, BLat.getBlock().getCommunicator().Comm.AverComm);
    }
  }
#ifdef MPI_ENABLED
  MPIAverageCommunicate(count);
#endif
}


template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::InterpolateCommunicate() {
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (auto& BLat : BlockLats) {
    intpCommunicate(BLat, BLat.getBlock().getCommunicator().Comm.IntpComm);
  }
#ifdef MPI_ENABLED
  MPIInterpolateCommunicate();
#endif
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::InterpolateCommunicate(std::int64_t count) {
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num)
#endif
  for (auto& BLat : BlockLats) {
    if (flbcomm::isActive(count, BLat.getLevel(), getMaxLevel())) {
      intpCommunicate(BLat, BLat.getBlock().getCommunicator().Comm.IntpComm);
    }
  }
#ifdef MPI_ENABLED
  MPIInterpolateCommunicate(count);
#endif
}


template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::Communicate() {
  // The supported ghost contract is the full exchange; Partial is explicit-only
  // experimental (NormalCommunicate / CommMode::Partial).
  FullCommunicate();
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::Communicate(std::int64_t count) {
  FullCommunicate(count);
}


template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::FullCommunicate() {
  NormalFullCommunicate();
  AverageCommunicate();
  InterpolateCommunicate();
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::FullCommunicate(std::int64_t count) {
  NormalFullCommunicate(count);
  AverageCommunicate(count);
  InterpolateCommunicate(count);
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::AllCommunicate() {
  NormalAllCommunicate();
  AverageCommunicate();
  InterpolateCommunicate();
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::AllCommunicate(std::int64_t count) {
  NormalAllCommunicate(count);
  AverageCommunicate(count);
  InterpolateCommunicate(count);
}


template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::EnableToleranceRho(T rhores) {
  for (auto& BLat : BlockLats) BLat.EnableToleranceRho(rhores);
}
template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::EnableToleranceU(T ures) {
  for (auto& BLat : BlockLats) BLat.EnableToleranceU(ures);
}

template <typename T, typename LatSet, typename TypePack>
T BlockLatticeManager<T, LatSet, TypePack>::getToleranceRho(int shift) {
  T maxres = T(0);
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) reduction(max : maxres)
#endif
  for (auto& BLat : BlockLats) {
    T temp;
    if (shift == 0) {
      temp = BLat.getToleranceRho();
    } else if (shift == -1) {
      int autoshift = BLat.getLevel() == std::uint8_t(0) ? 1 : 2;
      temp = BLat.getTolRho(autoshift);
    } else {
      temp = BLat.getTolRho(shift);
    }
    maxres = std::max(temp, maxres);
  }
#ifdef MPI_ENABLED
  // MPI_Allreduce synchronises its participants; a barrier before it would only
  // add a second round.
  mpi().allReduce(maxres, MPI_MAX);
#endif
  return maxres;
}

template <typename T, typename LatSet, typename TypePack>
T BlockLatticeManager<T, LatSet, TypePack>::getToleranceU(int shift) {
  T maxres = T(0);
#ifndef SingleBlock_OMP
#pragma omp parallel for num_threads(Thread_Num) reduction(max : maxres)
#endif
  for (auto& BLat : BlockLats) {
    T temp;
    if (shift == 0) {
      temp = BLat.getToleranceU();
    } else if (shift == -1) {
      int autoshift = BLat.getLevel() == std::uint8_t(0) ? 1 : 2;
      temp = BLat.getTolU(autoshift);
    } else {
      temp = BLat.getTolU(shift);
    }
    maxres = std::max(temp, maxres);
  }
#ifdef MPI_ENABLED
  mpi().allReduce(maxres, MPI_MAX);
#endif
  return maxres;
}


template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::normalCommunicate(BLOCKLATTICE& BLat) {
  const Communicator& communicator = BLat.getBlock().getCommunicator();

  std::size_t icomm{};
  for (const SharedComm& comm : communicator.Comm.Comms) {
    const BLOCKLATTICE& nBLat = BlockLats[this->BlockGeo.findBlockIndex(comm.SendBlockId)];
    const std::size_t size = comm.SendRecvCells.size();
    for (unsigned int k : BLat.getCommDirection()[icomm]){
      const auto& nPopsk = nBLat.template getField<POP<T, LatSet::q>>().getField(k);
      auto& Popsk = BLat.template getField<POP<T, LatSet::q>>().getField(k);
      for (std::size_t i = 0; i < size; i+=2) {
        Popsk.set(comm.SendRecvCells[i+1], nPopsk[comm.SendRecvCells[i]]);
      }
    }
    ++icomm;
  }
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::normalFullCommunicate(BLOCKLATTICE& BLat) {
  const Communicator& communicator = BLat.getBlock().getCommunicator();

  for (const SharedComm& comm : communicator.Comm.Comms) {
    const BLOCKLATTICE& nBLat = BlockLats[this->BlockGeo.findBlockIndex(comm.SendBlockId)];
    const std::size_t size = comm.SendRecvCells.size();

    for (unsigned int k = 0; k < LatSet::q; ++k){
      const auto& nPopsk = nBLat.template getField<POP<T, LatSet::q>>().getField(k);
      auto& Popsk = BLat.template getField<POP<T, LatSet::q>>().getField(k);
      for (std::size_t i = 0; i < size; i+=2) {
        Popsk.set(comm.SendRecvCells[i+1], nPopsk[comm.SendRecvCells[i]]);
      }
    }
  }
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::normalAllCommunicate(BLOCKLATTICE& BLat) {
  const Communicator& communicator = BLat.getBlock().getCommunicator();

  for (const SharedComm& comm : communicator.AllComm.Comms) {
    const BLOCKLATTICE& nBLat = BlockLats[this->BlockGeo.findBlockIndex(comm.SendBlockId)];
    const std::size_t size = comm.SendRecvCells.size();

    for (unsigned int k = 0; k < LatSet::q; ++k){
      const auto& nPopsk = nBLat.template getField<POP<T, LatSet::q>>().getField(k);
      auto& Popsk = BLat.template getField<POP<T, LatSet::q>>().getField(k);
      for (std::size_t i = 0; i < size; i+=2) {
        Popsk.set(comm.SendRecvCells[i+1], nPopsk[comm.SendRecvCells[i]]);
      }
    }
  }
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::averCommunicate(BLOCKLATTICE& BLat, const std::vector<SharedComm>& comms) {
  static constexpr std::size_t RecvOffset = flbcomm::AverSrcNum(LatSet::d);
  static constexpr std::size_t SendRecvOffset = RecvOffset + 1;

  for (const SharedComm& comm : comms) {
    const BLOCKLATTICE& nBLat = BlockLats[this->BlockGeo.findBlockIndex(comm.SendBlockId)];
    const std::size_t size = comm.SendRecvCells.size();
    const T OmegaF = nBLat.getOmega();
    const GenericArray<T>& nRhoF = nBLat.template getField<GenericRho>().getField(0);
    const GenericArray<Vector<T, LatSet::d>>& nUF =
      nBLat.template getField<VELOCITY<T, LatSet::d>>().getField(0);

    for (std::size_t i = 0; i < size; i += SendRecvOffset) {
      // get averaged(interpolated) rho and u
      T averRho = getAverage<T, LatSet::d>(nRhoF, i, comm.SendRecvCells);
      Vector<T, LatSet::d> averU = getAverage<T, LatSet::d>(nUF, i, comm.SendRecvCells);
      // get feq, peparing for pop conversion
      std::array<T, LatSet::q> feq{};
      Equilibrium<T, LatSet>::SecondOrder(feq, averU, averRho);

      // The recv slot addresses the cell this block writes; the geometry built
      // it and the write below cannot be bounds-checked after the fact.
      flbcomm::checkCellIndex(comm.SendRecvCells[i + RecvOffset], BLat.getN(),
                              BLat.getBlock().getBlockId(), comm.SendBlockId,
                              "averCommunicate");
      std::array<T*, LatSet::q> CellPop =
        BLat.template getField<POP<T, LatSet::q>>().getArray(comm.SendRecvCells[i+RecvOffset]);
      for (unsigned int k = 0; k < LatSet::q; ++k) {
        T averpop = getAverage<T, LatSet::d>(
          nBLat.template getField<POP<T, LatSet::q>>().getField(k), i, comm.SendRecvCells);
        // convert from fine to coarse
        *(CellPop[k]) = RefineConverter<T>::getPopC(averpop, feq[k], OmegaF);
      }
    }
  }
}

template <typename T, typename LatSet, typename TypePack>
void BlockLatticeManager<T, LatSet, TypePack>::intpCommunicate(BLOCKLATTICE& BLat, const std::vector<SharedComm>& comms) {
  static constexpr std::size_t RecvOffset = flbcomm::AverSrcNum(LatSet::d);
  static constexpr std::size_t SendRecvOffset = RecvOffset + 1;

  for (const SharedComm& comm : comms) {
    const BLOCKLATTICE& nBLat = BlockLats[this->BlockGeo.findBlockIndex(comm.SendBlockId)];
    const std::size_t size = comm.SendRecvCells.size();
    const T OmegaC = nBLat.getOmega();
    const GenericArray<T>& nRhoF = nBLat.template getField<GenericRho>().getField(0);
    const GenericArray<Vector<T, LatSet::d>>& nUF =
      nBLat.template getField<VELOCITY<T, LatSet::d>>().getField(0);

    for (std::size_t i = 0; i < size;) {
      if constexpr (LatSet::d == 2) {
        popIntpCommunicate<0>(BLat, nBLat, OmegaC, comm, nRhoF, nUF, i                  );
        popIntpCommunicate<1>(BLat, nBLat, OmegaC, comm, nRhoF, nUF, i += SendRecvOffset);
        popIntpCommunicate<2>(BLat, nBLat, OmegaC, comm, nRhoF, nUF, i += SendRecvOffset);
        popIntpCommunicate<3>(BLat, nBLat, OmegaC, comm, nRhoF, nUF, i += SendRecvOffset);
        i += SendRecvOffset;
      } else if constexpr (LatSet::d == 3) {
        popIntpCommunicate<0>(BLat, nBLat, OmegaC, comm, nRhoF, nUF, i                  );
        popIntpCommunicate<1>(BLat, nBLat, OmegaC, comm, nRhoF, nUF, i += SendRecvOffset);
        popIntpCommunicate<2>(BLat, nBLat, OmegaC, comm, nRhoF, nUF, i += SendRecvOffset);
        popIntpCommunicate<3>(BLat, nBLat, OmegaC, comm, nRhoF, nUF, i += SendRecvOffset);
        popIntpCommunicate<4>(BLat, nBLat, OmegaC, comm, nRhoF, nUF, i += SendRecvOffset);
        popIntpCommunicate<5>(BLat, nBLat, OmegaC, comm, nRhoF, nUF, i += SendRecvOffset);
        popIntpCommunicate<6>(BLat, nBLat, OmegaC, comm, nRhoF, nUF, i += SendRecvOffset);
        popIntpCommunicate<7>(BLat, nBLat, OmegaC, comm, nRhoF, nUF, i += SendRecvOffset);
        i += SendRecvOffset;
      }
    }
  }
}

template <typename T, typename LatSet, typename TypePack>
template <unsigned int D>
void BlockLatticeManager<T, LatSet, TypePack>::popIntpCommunicate(BLOCKLATTICE& BLat, const BLOCKLATTICE& nBLat, T OmegaC, const SharedComm& comm, 
const GenericArray<T>& nRhoF, const GenericArray<Vector<T, LatSet::d>>& nUF, std::size_t i) {
  static constexpr std::size_t RecvOffset = flbcomm::AverSrcNum(LatSet::d);
  // static constexpr std::size_t SendRecvOffset = RecvOffset + 1;

  T averRho = getInterpolation<D, T, LatSet::d>(nRhoF, i, comm.SendRecvCells);
  Vector<T, LatSet::d> averU = getInterpolation<D, T, LatSet::d>(nUF, i, comm.SendRecvCells);

  std::array<T, LatSet::q> feq{};
  Equilibrium<T, LatSet>::SecondOrder(feq, averU, averRho);

  flbcomm::checkCellIndex(comm.SendRecvCells[i + RecvOffset], BLat.getN(),
                          BLat.getBlock().getBlockId(), comm.SendBlockId,
                          "popIntpCommunicate");
  std::array<T*, LatSet::q> CellPop =
    BLat.template getField<POP<T, LatSet::q>>().getArray(comm.SendRecvCells[i+RecvOffset]);
  for (unsigned int k = 0; k < LatSet::q; ++k) {
    T averpop = getInterpolation<D, T, LatSet::d>(
      nBLat.template getField<POP<T, LatSet::q>>().getField(k), i, comm.SendRecvCells);
    // convert from coarse to fine
    *(CellPop[k]) = RefineConverter<T>::getPopF(averpop, feq[k], OmegaC);
  }
}
