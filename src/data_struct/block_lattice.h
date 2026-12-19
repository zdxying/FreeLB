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

// block_lattice.h

#pragma once

#include "data_struct/block_lattice_base.h"
// AbstractConverter
#include "lbm/unit_converter.h"

#include "data_struct/voxel_map.h"
// coalesced plain-communication plans
#include "parallel/comm_plan.h"

#ifdef _HIDDEN_PROFILE
// Instrumentation for benchmarks/hidden_comm.  Compiled out unless
// _HIDDEN_PROFILE is defined; the benchmark enables it and prints the breakdown.
struct HiddenCommProfile {
  double collideFirst{};
  double send{};
  double recv{};
  double collideLast{};
  double waitall{};
  double shared{};
  double set{};
  long calls{};
  long sendRequests{};
};
inline HiddenCommProfile g_hiddenCommProfile;
#endif


// block structure for refined lattice
template <typename T, typename LatSet, typename TypePack>
class BlockLattice : public BlockLatticeBase<T, LatSet, TypePack> {
 public:
  using CellType = Cell<T, LatSet, TypePack>;
  using LatticeSet = LatSet;
  using FloatType = T;
  using FieldTypePack = TypePack;

  using GenericRho = typename FindGenericRhoType<T, TypePack>::type;

#ifdef __CUDACC__
  using cudev_TypePack = typename ExtractCudevFieldPack<TypePack>::cudev_pack;
  using cudev_BlockLattice = cudev::BlockLattice<T, LatSet, cudev_TypePack>;
#endif

 protected:
  // Experimental: CommMode::Partial only.  The direction tables are built
  // lazily by ensurePartialDirections() when Partial is actually requested;
  // the constructor and the Full/All paths do not classify populations.
  mutable std::vector<std::vector<unsigned int>> CommDirection;
  mutable bool _partialDirectionsReady = false;
  void ensurePartialDirections() const;
#ifdef MPI_ENABLED
  mutable std::vector<std::vector<unsigned int>> RecvDirection;
  mutable std::vector<std::vector<unsigned int>> SendDirection;
#endif

  // Hidden step split: phase 1 collides the base slab a same-level exchange
  // can send, phase 2 the remaining cells.  The lists are built once per block
  // and used with and without MPI.
  std::vector<std::size_t> _collideFirst;
  std::vector<std::size_t> _collideLast;
  // _collideLast minus the cells a full exchange refreshes
  std::vector<std::size_t> _collideLastFull;
  // membership of _collideFirst by cell id, for the voxel-filtered iteration
  std::vector<bool> _isCollideFirst;
  // cells a full exchange overwrites (non-MPI single-pass skip)
  std::vector<bool> _isReceiveFull;

  void initHiddenCommunication();

  // omega = 1 / tau
  T Omega;
  // 1 - omega
  T _Omega;
  // 1 - omega/2
  T fOmega;

  // tolerance
  T RhoRes;
  GenericArray<T> RhoOld;
  T URes;
  GenericArray<Vector<T, LatSet::d>> UOld;

#ifdef __CUDACC__
  T* devOmega = nullptr;
  T* dev_Omega = nullptr;
  T* dev_fOmega = nullptr;
  cudev_BlockLattice* dev_BlockLat = nullptr;
#endif

 public:
  template <typename... FIELDPTRS>
  BlockLattice(Block<T, LatSet::d>& block, AbstractConverter<T>& conv,
               std::tuple<FIELDPTRS...> fieldptrs);
  ~BlockLattice() {
#ifdef __CUDACC__
    if (devOmega) cuda_free(devOmega);
    if (dev_Omega) cuda_free(dev_Omega);
    if (dev_fOmega) cuda_free(dev_fOmega);
    if (dev_BlockLat) cuda_free(dev_BlockLat);
#endif
  }

#ifdef __CUDACC__
  void InitDeviceData() {
    devOmega = cuda_malloc<T>(1);
    dev_Omega = cuda_malloc<T>(1);
    dev_fOmega = cuda_malloc<T>(1);
    host_to_device(devOmega, &Omega, 1);
    host_to_device(dev_Omega, &_Omega, 1);
    host_to_device(dev_fOmega, &fOmega, 1);
    constructInDevice();
  }
  void constructInDevice() {
    dev_BlockLat = cuda_malloc<cudev_BlockLattice>(1);
    cudev_BlockLattice temp(this->dev_Delta_Index, this->dev_Fields, devOmega, dev_Omega,
                            dev_fOmega);
    host_to_device(dev_BlockLat, &temp, 1);
  }
  cudev_BlockLattice* get_devObj() { return dev_BlockLat; }
#endif

  std::array<T*, LatSet::q> getPop(std::size_t id) {
    return this->template getField<POP<T, LatSet::q>>().getArray(id);
  }

  inline T getOmega() const { return Omega; }
  inline T get_Omega() const { return _Omega; }
  inline T getfOmega() const { return fOmega; }

  // Experimental: Partial-only direction tables; calling these materializes the
  // tables on first use.  getCommDirection() is used by the local Partial copy.
  const std::vector<std::vector<unsigned int>>& getCommDirection() const {
    ensurePartialDirections();
    return CommDirection;
  }
#ifdef MPI_ENABLED
  const std::vector<std::vector<unsigned int>>& getMPIRecvDirection() const {
    ensurePartialDirections();
    return RecvDirection;
  }
  const std::vector<std::vector<unsigned int>>& getMPISendDirection() const {
    ensurePartialDirections();
    return SendDirection;
  }
#endif

  void Stream();

  template <typename CELLDYNAMICS, typename ArrayType>
  void ApplyCellDynamics(const ArrayType& flagarr);

  template <typename CELLDYNAMICS>
  void ApplyCellDynamics();

  template <typename CELLDYNAMICS>
  void ApplyCellDynamics(const Genericvector<std::size_t>& Idx);

  // Hidden communication is split in two halves so that the manager can run the
  // halo refresh after EVERY block has collided the cells a neighbour reads,
  // otherwise the values copied would be pre-collision.
  //
  // First half: apply the dynamics to the base slab a same-level exchange can
  // send (one layer for Full/Partial, overlap layers for All).  The manager
  // starts receives and packs sends between the two halves.
  template <typename CELLDYNAMICS, typename ArrayType>
  void ApplyCellDynamicsWithHiddenCommFirst(const ArrayType& flagarr);

  // Second half: apply the dynamics to the remaining cells.  The halo is
  // refreshed afterwards by the manager, in the same order a normal communicate
  // uses.  skipReceive selects the list without the cells a full exchange
  // overwrites.
  template <typename CELLDYNAMICS, typename ArrayType>
  void ApplyCellDynamicsWithHiddenCommLast(const ArrayType& flagarr, bool skipReceive = false);

  // Non-MPI hidden schedule: no messages to overlap, so one collision pass;
  // the receive cells a full exchange overwrites are skipped.
  template <typename CELLDYNAMICS, typename ArrayType>
  void ApplyCellDynamicsWithHiddenCommLocal(const ArrayType& flagarr);

#ifdef MPI_ENABLED
  // Experimental Partial-only packing helpers (the supported Full/All paths
  // use packFullSend/packFullRecv below).  The manager owns one buffer per
  // target rank and asks each block to fill its slice.
  std::size_t normalSendSize(std::size_t commIdx) const {
    ensurePartialDirections();
    return this->getBlock().getCommunicator().DirSends[commIdx].Cells.size() *
           SendDirection[commIdx].size();
  }
  std::size_t normalRecvSize(std::size_t commIdx) const {
    ensurePartialDirections();
    return this->getBlock().getCommunicator().DirRecvs[commIdx].Cells.size() *
           RecvDirection[commIdx].size();
  }
  template <typename buffer_type>
  void packNormalSend(std::size_t commIdx, buffer_type& buffer, std::size_t offset);
  template <typename buffer_type>
  void unpackNormalRecv(std::size_t commIdx, const buffer_type& buffer, std::size_t offset);

  // Same, for the full-direction exchanges (MPIComm when all is false, the
  // wider AllMPIComm when it is true).
  std::size_t fullSendSize(std::size_t commIdx, bool all) const {
    return (all ? this->getBlock().getCommunicator().AllMPIComm.Sends[commIdx].Cells.size()
                : this->getBlock().getCommunicator().MPIComm.Sends[commIdx].Cells.size()) *
           LatSet::q;
  }
  std::size_t fullRecvSize(std::size_t commIdx, bool all) const {
    return (all ? this->getBlock().getCommunicator().AllMPIComm.Recvs[commIdx].Cells.size()
                : this->getBlock().getCommunicator().MPIComm.Recvs[commIdx].Cells.size()) *
           LatSet::q;
  }
  template <typename buffer_type>
  void packFullSend(std::size_t commIdx, buffer_type& buffer, std::size_t offset, bool all);
  template <typename buffer_type>
  void unpackFullRecv(std::size_t commIdx, const buffer_type& buffer, std::size_t offset,
                      bool all);
#endif

  template <typename DYNAMICS, typename elementType>
  void ApplyDynamics(const Genericvector<elementType>& Idx);

  template <typename CELLDYNAMICS, typename ArrayType>
  void ApplyInnerCellDynamics(const ArrayType& flagarr);

  template <typename CELLDYNAMICS>
  void ApplyInnerCellDynamics();

#ifdef __CUDACC__

  void CuDevStream();

  // Cell dynamics on the GPU.  CELLTYPE is the cell the task selector was built
  // around; its trailing POPPOLICY parameter selects the POP storage strategy
  // (cudev::DirectPop streams from global memory, cudev::RegPop keeps the q
  // populations in registers for the duration of the dynamics, and
  // cudev::LazyRegPop loads that cache only after the selector matches a task).
  // The block size is derived from the strategy: the register footprint wants a
  // multiple of the warp size rather than THREADS_PER_BLOCK.
  template <typename CELLDYNAMICS, typename CELLTYPE, typename ArrayType>
  void CuDevApplyCellDynamics(ArrayType& flagarr);

  template <typename CELLDYNAMICS, typename CELLTYPE>
  void CuDevApplyCellDynamics();

#endif

  // tolerance
  void EnableToleranceRho(T rhores = T(1e-5));
  void EnableToleranceU(T ures = T(1e-5));
  T getToleranceRho();
  T getToleranceU();
  // get inner block tolerance
  T getTolRho(int shift = 1);
  T getTolU(int shift = 1);

#ifdef MPI_ENABLED

  // Elements this block contributes to a cross-level message.  Aver and Intp
  // pack the same layout: AverSrcNum source cells per q values.
  std::size_t crossSendSize(const DistributedComm& comm) const {
    return flbcomm::crossSendElements(comm.Cells.size(), LatSet::d, LatSet::q);
  }
  std::size_t crossRecvSize(const DistributedComm& comm) const {
    return flbcomm::crossRecvElements(comm.Cells.size(), LatSet::q);
  }

  template <typename buffer_type>
  void packAverSend(const DistributedComm& comm, buffer_type& buffer,
                    std::size_t offset);
  template <typename buffer_type>
  void packIntpSend(const DistributedComm& comm, buffer_type& buffer,
                    std::size_t offset);
  template <typename buffer_type>
  void unpackCrossRecv(const DistributedComm& comm, const buffer_type& buffer,
                       std::size_t offset);

  template <unsigned int D, typename buffer_type>
  void popIntp(T OmegaC, const std::vector<std::size_t>& sends, 
  const GenericArray<T>& RhoArr, const GenericArray<Vector<T, LatSet::d>>& UArr, std::size_t i,
  buffer_type& buffer, std::size_t& bufidx);
  
#endif
};

#ifdef __CUDACC__

template <typename T, typename LatSet, typename TypePack>
__global__ void CuDevStreamKernel(cudev::BlockLattice<T, LatSet, TypePack>* blocklat) {
  unsigned int id = blockIdx.x * blockDim.x + threadIdx.x;
  blocklat->Stream(id);
}

// (the old bounds-checked kernel variants were removed: the active kernels
// above now take the cell count and early-return themselves)
//
// One kernel serves every POP storage strategy: CELLTYPE is the cell the task
// selector was built around, and its trailing POPPOLICY parameter decides
// whether the populations stream from global memory (DirectPop), stay in
// registers for the whole dynamics (RegPop), or load only after the selector
// matches a task (LazyRegPop).  The selector activates a LazyRegPop cell on a
// match; Cell::flush() is a no-op under DirectPop and stores only activated
// cells under LazyRegPop, which is what allows the unconditional call below.
template <typename T, typename LatSet, typename TypePack, typename CELLTYPE,
          typename CELLDYNAMICS, typename ArrayType>
__global__ void CuDevApplyCellDynamicsKernel(
    cudev::BlockLattice<T, LatSet, TypePack>* blocklat, ArrayType* flagarr, std::size_t n) {
  static_assert(std::is_same_v<typename CELLDYNAMICS::CellType, CELLTYPE>,
                "the cell type must match the one the task selector was built around; "
                "rebuild the task list with tmp::RebindSelector");
  std::size_t idx = blockIdx.x * blockDim.x + threadIdx.x;
  if (idx >= n) return;  // grid is rounded up to the block size
  CELLTYPE cell(idx, blocklat);
  CELLDYNAMICS::Execute(flagarr->operator[](idx), cell);
  cell.flush();
}

template <typename T, typename LatSet, typename TypePack, typename CELLTYPE,
          typename CELLDYNAMICS>
__global__ void CuDevApplyCellDynamicsKernel(
    cudev::BlockLattice<T, LatSet, TypePack>* blocklat, std::size_t n) {
  static_assert(std::is_same_v<typename CELLDYNAMICS::CellType, CELLTYPE>,
                "the cell type must match the one the task selector was built around; "
                "rebuild the task list with tmp::RebindSelector");
  std::size_t idx = blockIdx.x * blockDim.x + threadIdx.x;
  if (idx >= n) return;  // grid is rounded up to the block size
  CELLTYPE cell(idx, blocklat);
  // No flag dispatch here: every cell runs the dynamics, so a lazy cell has
  // to load its cache explicitly.
  cell.activate();
  CELLDYNAMICS::apply(cell);
  cell.flush();
}

// One fused launch for every same-rank halo link.  The table is built per
// geometry generation and invalidated on a block rebuild.
//
// DPT is how many directions one thread copies.  DPT == q reads the 32-byte
// link struct once; DPT == 1 spreads the same copy over q times more threads
// and re-reads that struct q times.  Neither wins everywhere: a small table
// leaves DPT == q too few threads to hide memory latency, a large one makes
// the repeated struct reads cost more than the extra threads buy.  The
// launcher picks by pair count.
template <typename T, typename LatSet, typename TypePack, typename Pair, unsigned int DPT>
__global__ void CuDevCopyHaloPairKernel(const Pair* pairs, std::size_t pairCount) {
  static_assert(LatSet::q % DPT == 0, "directions per thread must divide q");
  const std::size_t total = pairCount * (LatSet::q / DPT);
  const std::size_t idx = blockIdx.x * blockDim.x + threadIdx.x;
  if (idx >= total) return;
  const unsigned int chunk = static_cast<unsigned int>(idx / pairCount);
  const std::size_t p = idx % pairCount;
  cudev::Cell<T, LatSet, TypePack> srcCell(pairs[p].srcCell, pairs[p].src);
  cudev::Cell<T, LatSet, TypePack> dstCell(pairs[p].dstCell, pairs[p].dst);
#pragma unroll
  for (unsigned int d = chunk * DPT; d < (chunk + 1) * DPT; ++d) dstCell[d] = srcCell[d];
}

// One launch rotates every block (q threads per block).  Rotating block by
// block with CuDevStreamKernel costs one launch each: 0.054 ms/step at eight
// blocks against 0.007 here.  A block's rotation only has to follow its own
// collision, and no collision reads another block, so rotating all of them
// after all collisions have been enqueued is the same result.
template <typename T, typename LatSet, typename TypePack>
__global__ void CuDevStreamAllKernel(cudev::BlockLattice<T, LatSet, TypePack>** blocklats,
                                     std::size_t blockCount) {
  const std::size_t t = blockIdx.x * blockDim.x + threadIdx.x;
  if (t >= blockCount * LatSet::q) return;
  blocklats[t / LatSet::q]->Stream(static_cast<unsigned int>(t % LatSet::q));
}

#endif

// block lattice manager
template <typename T, typename LatSet, typename TypePack>
class BlockLatticeManager : public BlockLatticeManagerBase<T, LatSet, TypePack> {
 public:
  using FIELDS = typename ExtractFieldPack<TypePack>::pack1;
  using FIELDPTRS = typename ExtractFieldPack<TypePack>::pack2;
  using ALLFIELDS = typename ExtractFieldPack<TypePack>::mergedpack;

  using BLOCKLATTICE = BlockLattice<T, LatSet, ALLFIELDS>;
  using CellType = Cell<T, LatSet, ALLFIELDS>;
  using FloatType = T;
  using LatticeSet = LatSet;

  using GenericRho = typename GetGenericRhoType<T, FIELDS>::type;

#ifdef __CUDACC__
  struct DevHaloPair {
    typename BLOCKLATTICE::cudev_BlockLattice* src;
    typename BLOCKLATTICE::cudev_BlockLattice* dst;
    std::size_t srcCell;
    std::size_t dstCell;
  };
#endif

 private:
  std::vector<BlockLattice<T, LatSet, ALLFIELDS>> BlockLats;
  AbstractConverter<T>& Conv;

#ifdef __CUDACC__
  DevHaloPair* _devHaloPairs = nullptr;
  std::size_t _devHaloPairCount = 0;
  // Device handles of every local block, for the single rotation launch.
  typename BLOCKLATTICE::cudev_BlockLattice** _devBlockLats = nullptr;
  std::size_t _devBlockLatCount = 0;
  std::uint64_t _devHaloGeneration = 0;
  bool _devHaloValid = false;
  void InvalidateDeviceHalo();
  void EnsureDeviceHalo();
#endif

  using buffer_type = ::buffer_type<T>;

#ifdef MPI_ENABLED
  // Coalesced plans, one vector entry per active depth (see
  // flbcomm::activeDepth()).  Index maxLevel is the unfiltered exchange; the
  // lower indices are what the level-filtered (count) overloads use, and each
  // is built on first use.
  //
  // Experimental Partial only: the dir plan drives NormalCommunicate() and the
  // explicit hidden CommMode::Partial step (they exchange the same links).  One
  // message per target rank, refs ordered by the receiver-derived Order; the
  // group tag is DirTag.
  std::vector<flbcomm::CommPlan<buffer_type>> _dirPlans;
  //
  // Full/All: the group tag is FullTag/AllTag; these order the refs by the
  // (receiver block, sender block) pair instead.
  std::vector<flbcomm::CommPlan<buffer_type>> _fullPlans;
  std::vector<flbcomm::CommPlan<buffer_type>> _allPlans;
  // Cross-level Aver/Intp plans, one entry per active depth.  They use the
  // offset-based pack/unpack and the AverTag/IntpTag slots.
  std::vector<flbcomm::CommPlan<buffer_type>> _averPlans;
  std::vector<flbcomm::CommPlan<buffer_type>> _intpPlans;
  // Geometry generation a plan was built against lives on the plan itself
  // (flbcomm::CommPlan::Generation).  A manager-wide value would be shared by
  // every depth and exchange, so building one plan would vouch for the older
  // ones -- exactly the stale plan that InitVoxelMap() used to let through.
  void checkPlanGeneration(const flbcomm::CommPlan<buffer_type>& plan) const {
    flbcomm::checkPlanStamp(plan.Generation,
                            this->BlockGeo.getGeometryGeneration(),
                            "BlockLatticeManager");
  }
  void initDirPlan(std::size_t depth);
  void initFullPlan(bool all, std::size_t depth);
  void initCrossPlan(flbcomm::CrossMode mode, std::size_t depth);
  void runCrossPlan(flbcomm::CrossMode mode, std::size_t depth);
  const std::vector<DistributedComm>& crossComms(flbcomm::CrossMode mode,
                                                 std::size_t block, bool send);
  // Post the receives/sends of a plan, and wait/unpack the receives.  Split so
  // the plain path can run the shared-memory copy while the messages are in
  // flight; hidden uses the same pieces around its collision split.  The plan's
  // own persistent requests, so neither call allocates.
  void postPlanExchange(flbcomm::CommPlan<buffer_type>& plan, flbcomm::CommMode Mode);
  void finishPlanExchange(flbcomm::CommPlan<buffer_type>& plan, flbcomm::CommMode Mode);
#endif

  // Experimental Partial only: materialize every block's direction tables
  // before an exchange packs/unpacks them in parallel.
  void ensurePartialDirections();

  // Shared copy + MPI exchange.  The plan is posted first, then the local halo
  // is refreshed while the messages are in flight, then the receives are
  // waited/unpacked.  `depth` is the sub-cycled depth (maxLevel for the
  // unfiltered call).
  template <flbcomm::CommMode Mode>
  void normalCommunicateOverlapped(std::size_t depth);

 public:
  template <typename... FIELDPTRTYPES>
  BlockLatticeManager(BlockGeometry<T, LatSet::d>& blockgeo, AbstractConverter<T>& conv,
                      FIELDPTRTYPES*... fieldptrs);
  template <typename INITVALUEPACK, typename... FIELDPTRTYPES>
  BlockLatticeManager(BlockGeometry<T, LatSet::d>& blockgeo, INITVALUEPACK& initvalues,
                      AbstractConverter<T>& conv, FIELDPTRTYPES*... fieldptrs);

  void Init();
#ifdef __CUDACC__
  ~BlockLatticeManager() { InvalidateDeviceHalo(); }
#endif
  template <typename... InitValues>
  void Init(BlockGeometryHelper<T, LatSet::d>& GeoHelper,
            const std::tuple<InitValues...>& initvalues);

#ifdef MPI_ENABLED
  // Plan lookup, used by the exchange paths.  Public so a test or a diagnostic
  // can inspect the geometry generation a plan was built against; the plan is
  // built lazily on first use for that depth.
  flbcomm::CommPlan<buffer_type>& planFor(flbcomm::CommMode Mode, std::size_t depth);
  flbcomm::CommPlan<buffer_type>& crossPlanFor(flbcomm::CrossMode mode, std::size_t depth);
#endif

  template <typename Func>
  void ForEachField(Func&& func) {
    this->Fields.ForEachField(std::forward<Func>(func));
  }

  template <typename FieldType>
  void addField(BlockFieldManager<FieldType, T, LatSet::d>& field) {
    this->FieldPtrs.template addField<FieldType>(field);
    // constexpr std::size_t ith = this->FieldPtrs.is_at_index<FieldType>() +
    // FIELDS::size;
    int i = 0;
    for (auto& blocklat : BlockLats) {
      // blocklat.template addField<FieldType, ith>(field);
      blocklat.template addField<FieldType>(field.getBlockField(i));
      ++i;
    }
  }

  AbstractConverter<T>& getConverter() { return Conv; }

  // get block lattice with block id
  BlockLattice<T, LatSet, ALLFIELDS>& findBlockLat(int blockid) {
    for (BlockLattice<T, LatSet, ALLFIELDS>& blocklat : BlockLats) {
      if (blocklat.getBlock().getBlockId() == blockid) return blocklat;
    }
    std::cerr << "[BlockLatticeManager]: can't find blocklat with blockid " << blockid
              << std::endl;
    exit(1);
  }

  inline std::uint8_t getMaxLevel() const { return this->BlockGeo.getMaxLevel(); }

  BlockLattice<T, LatSet, ALLFIELDS>& getBlockLat(int i) { return BlockLats[i]; }
  const BlockLattice<T, LatSet, ALLFIELDS>& getBlockLat(int i) const {
    return BlockLats[i];
  }
  std::vector<BlockLattice<T, LatSet, ALLFIELDS>>& getBlockLats() { return BlockLats; }
  const std::vector<BlockLattice<T, LatSet, ALLFIELDS>>& getBlockLats() const {
    return BlockLats;
  }

  void Stream(std::int64_t count);
  void Stream();

  template <typename CELLDYNAMICS, typename FieldType>
  void ApplyCellDynamics(std::int64_t count,
                         const BlockFieldManager<FieldType, T, LatSet::d>& BFM);
  template <typename CELLDYNAMICS, typename FieldType>
  void ApplyCellDynamics(const BlockFieldManager<FieldType, T, LatSet::d>& BFM);

  template <typename CELLDYNAMICS>
  void ApplyCellDynamics(std::int64_t count);
  template <typename CELLDYNAMICS>
  void ApplyCellDynamics();

  template <typename CELLDYNAMICS>
  void ApplyCellDynamics(std::int64_t count,
                         const GenericvectorManager<std::size_t>& blockids);
  template <typename CELLDYNAMICS>
  void ApplyCellDynamics(const GenericvectorManager<std::size_t>& blockids);

  template <typename DYNAMICS, typename elementType>
  void ApplyDynamics(std::int64_t count,
                     const GenericvectorManager<elementType>& blockids);
  template <typename DYNAMICS, typename elementType>
  void ApplyDynamics(const GenericvectorManager<elementType>& blockids);


  template <typename CELLDYNAMICS, typename FieldType>
  void ApplyInnerCellDynamics(std::int64_t count,
                              const BlockFieldManager<FieldType, T, LatSet::d>& BFM);
  template <typename CELLDYNAMICS, typename FieldType>
  void ApplyInnerCellDynamics(const BlockFieldManager<FieldType, T, LatSet::d>& BFM);

  template <typename CELLDYNAMICS>
  void ApplyInnerCellDynamics(std::int64_t count);
  template <typename CELLDYNAMICS>
  void ApplyInnerCellDynamics();

#ifdef __CUDACC__

  void CuDevStream();

  // Forwards to BlockLattice::CuDevApplyCellDynamics, threading CELLTYPE (the
  // cell the task selector was built around) through so that the POP storage
  // strategy reaches the kernel.
  template <typename CELLDYNAMICS, typename CELLTYPE, typename FieldType>
  void CuDevApplyCellDynamics(BlockFieldManager<FieldType, T, LatSet::d>& BFM);

  template <typename CELLDYNAMICS, typename CELLTYPE>
  void CuDevApplyCellDynamics();

  // Host-staged reference: full POP through the host exchange.  Not a
  // performance path.
  template <typename CELLDYNAMICS, typename CELLTYPE, typename FieldType>
  void CuDevHostStagedStep(BlockFieldManager<FieldType, T, LatSet::d>& BFM);

  // Same-rank multi-block: all local blocks collide/stream, then one fused
  // halo launch.  Additive to the single-block entry points.
  template <typename CELLDYNAMICS, typename CELLTYPE, typename FieldType>
  void CuDevMultiBlockStep(BlockFieldManager<FieldType, T, LatSet::d>& BFM);

  // Same-rank multi-block cell dynamics without stream/halo (output passes
  // such as rho/U).  Additive to the single-block entry points.
  template <typename CELLDYNAMICS, typename CELLTYPE, typename FieldType>
  void CuDevMultiBlockApplyCellDynamics(
    BlockFieldManager<FieldType, T, LatSet::d>& BFM);

  // Build (if stale) and run the fused halo only.
  void CuDevLocalFullCommunicate();

#endif

  template <typename Func>
  void ForEachBlockLattice(Func&& func) {
    for (auto& blocklat : BlockLats) {
      func(blocklat);
    }
  }

  template <typename Func>
  void ForEachBlockLattice(std::int64_t count, Func&& func) {
    for (auto& blocklat : BlockLats) {
      if (flbcomm::isActive(count, blocklat.getLevel(), getMaxLevel())) {
        func(blocklat);
      }
    }
  }


#ifdef MPI_ENABLED

  void MPIAverageCommunicate();
  void MPIAverageCommunicate(std::int64_t count);

  void MPIInterpolateCommunicate();
  void MPIInterpolateCommunicate(std::int64_t count);

#endif


  // ApplyCellDynamics with hidden communicate, no barrier.  Mode selects the
  // communicator set that is overlapped with the collision: Full/All are the
  // full-population exchanges; Partial is the experimental direction-filtered
  // exchange (equivalent to Full only under narrow conditions and must be
  // requested explicitly).  The collision split and the send/pack order are
  // identical for all three.
  template <typename CELLDYNAMICS, flbcomm::CommMode Mode = flbcomm::CommMode::Full,
            typename FieldType>
  void ApplyCellDynamicsWithHiddenComm(const BlockFieldManager<FieldType, T, LatSet::d>& BFM);

  // Level-filtered form for sub-cycled AMR steps: plan, collision phases and
  // local halo copy all share flbcomm::isActive over activeDepth(count).
  template <typename CELLDYNAMICS, flbcomm::CommMode Mode = flbcomm::CommMode::Full,
            typename FieldType>
  void ApplyCellDynamicsWithHiddenComm(
    std::int64_t count, const BlockFieldManager<FieldType, T, LatSet::d>& BFM);


  // Experimental: direction-filtered Partial exchange.  It refreshes only the
  // populations in the per-link direction subset and is not a complete ghost
  // exchange; Full/All are the supported ghost contract.
  void NormalCommunicate();
  void NormalCommunicate(std::int64_t count);

  void NormalFullCommunicate();
  void NormalFullCommunicate(std::int64_t count);

  void NormalAllCommunicate();
  void NormalAllCommunicate(std::int64_t count);

  void AverageCommunicate();
  void AverageCommunicate(std::int64_t count);

  void InterpolateCommunicate();
  void InterpolateCommunicate(std::int64_t count);

  // Supported default: the full exchange (equivalent to FullCommunicate).
  void Communicate();
  void Communicate(std::int64_t count);

  void FullCommunicate();
  void FullCommunicate(std::int64_t count);

  void AllCommunicate();
  void AllCommunicate(std::int64_t count);

  // tolerance
  void EnableToleranceRho(T rhores = T(1e-5));
  void EnableToleranceU(T ures = T(1e-5));
  T getToleranceRho(int shift = 0);
  T getToleranceU(int shift = 0);

 private:
  void normalCommunicate(BLOCKLATTICE& BLat);
  void normalFullCommunicate(BLOCKLATTICE& BLat);
  void normalAllCommunicate(BLOCKLATTICE& BLat);
  template <flbcomm::CommMode Mode>
  bool hasSameLevelExchange(std::int64_t count) const;
  void averCommunicate(BLOCKLATTICE& BLat, const std::vector<SharedComm>& comms);
  void intpCommunicate(BLOCKLATTICE& BLat, const std::vector<SharedComm>& comms);
  template <unsigned int D>
  void popIntpCommunicate(BLOCKLATTICE& BLat, const BLOCKLATTICE& nBLat, T OmegaC, const SharedComm& comm, 
  const GenericArray<T>& nRhoF, const GenericArray<Vector<T, LatSet::d>>& nUF, std::size_t i);
};

// coupling block lattice manager
template <typename BlockLatManager0, typename BlockLatManager1>
class BlockLatManagerCoupling {
 public:
  using T = typename BlockLatManager0::FloatType;
  using CELL0 = typename BlockLatManager0::CellType;
  using CELL1 = typename BlockLatManager1::CellType;
  using LatSet0 = typename BlockLatManager0::LatticeSet;
  using LatSet1 = typename BlockLatManager1::LatticeSet;

  BlockLatManagerCoupling(BlockLatManager0& blocklatman0, BlockLatManager1& blocklatman1)
      : BlockLatMan0(blocklatman0), BlockLatMan1(blocklatman1) {}

  BlockLatManager0& getLat0() {return BlockLatMan0;}
  BlockLatManager1& getLat1() {return BlockLatMan1;}

  template <typename CELLDYNAMICS, typename BLOCKFIELDMANAGER>
  void ApplyCellDynamics(std::int64_t count, const BLOCKFIELDMANAGER& BFM) {
    int size = static_cast<int>(BlockLatMan0.getBlockLats().size());
#pragma omp parallel for num_threads(Thread_Num)
    for (int iblock = 0; iblock < size; ++iblock) {
      auto& blocklat0 = BlockLatMan0.getBlockLat(iblock);
      auto& blocklat1 = BlockLatMan1.getBlockLat(iblock);
      if (flbcomm::isActive(count, blocklat0.getLevel(), BlockLatMan0.getMaxLevel())) {
        const auto& flagArray = BFM.getBlockField(iblock).getField(0);
        CELL0 cell0(0, blocklat0);
        CELL1 cell1(0, blocklat1);
        const std::size_t voxNum = blocklat0.getVoxNum();
        #ifdef _VOX_ENABLED
        const VoxelMap& map = blocklat0.getBlock().getVoxelMap();
        if (map.isInitialized()) {
          for (std::size_t id = 0; id < voxNum; ++id) {
            const std::size_t cellId = map[id];
            cell0.setId(cellId);
            cell1.setId(cellId);
            CELLDYNAMICS::Execute(flagArray[cellId], cell0, cell1);
          }
          continue;
        }
        #endif
        for (std::size_t id = 0; id < voxNum; ++id) {
          cell0.setId(id);
          cell1.setId(id);
          CELLDYNAMICS::Execute(flagArray[id], cell0, cell1);
        }
      }
    }
  }

  template <typename CELLDYNAMICS, typename BLOCKFIELDMANAGER>
  void ApplyCellDynamics(const BLOCKFIELDMANAGER& BFM) {
    int size = static_cast<int>(BlockLatMan0.getBlockLats().size());
#pragma omp parallel for num_threads(Thread_Num)
    for (int iblock = 0; iblock < size; ++iblock) {
      auto& blocklat0 = BlockLatMan0.getBlockLat(iblock);
      auto& blocklat1 = BlockLatMan1.getBlockLat(iblock);
      const auto& flagArray = BFM.getBlockField(iblock).getField(0);
      CELL0 cell0(0, blocklat0);
      CELL1 cell1(0, blocklat1);
      const std::size_t voxNum = blocklat0.getVoxNum();
      #ifdef _VOX_ENABLED
      const VoxelMap& map = blocklat0.getBlock().getVoxelMap();
      if (map.isInitialized()) {
        for (std::size_t id = 0; id < voxNum; ++id) {
          const std::size_t cellId = map[id];
          cell0.setId(cellId);
          cell1.setId(cellId);
          CELLDYNAMICS::Execute(flagArray[cellId], cell0, cell1);
        }
        continue;
      }
      #endif
      for (std::size_t id = 0; id < voxNum; ++id) {
        cell0.setId(id);
        cell1.setId(id);
        CELLDYNAMICS::Execute(flagArray[id], cell0, cell1);
      }
    }
  }

  template <typename DYNAMICS>
  void ApplyCellDynamics() {
    int size = static_cast<int>(BlockLatMan0.getBlockLats().size());
#pragma omp parallel for num_threads(Thread_Num)
    for (int iblock = 0; iblock < size; ++iblock) {
      auto& blocklat0 = BlockLatMan0.getBlockLat(iblock);
      auto& blocklat1 = BlockLatMan1.getBlockLat(iblock);
      CELL0 cell0(0, blocklat0);
      CELL1 cell1(0, blocklat1);
      const std::size_t voxNum = blocklat0.getVoxNum();
      #ifdef _VOX_ENABLED
      const VoxelMap& map = blocklat0.getBlock().getVoxelMap();
      if (map.isInitialized()) {
        for (std::size_t id = 0; id < voxNum; ++id) {
          const std::size_t cellId = map[id];
          cell0.setId(cellId);
          cell1.setId(cellId);
          DYNAMICS::apply(cell0, cell1);
        }
        continue;
      }
      #endif
      for (std::size_t id = 0; id < voxNum; ++id) {
        cell0.setId(id);
        cell1.setId(id);
        DYNAMICS::apply(cell0, cell1);
      }
    }
  }

  template <typename CELLDYNAMICS, typename BLOCKFIELDMANAGER>
  void ApplyInnerCellDynamics(std::int64_t count, const BLOCKFIELDMANAGER& BFM) {
    int size = static_cast<int>(BlockLatMan0.getBlockLats().size());
#pragma omp parallel for num_threads(Thread_Num)
    for (int iblock = 0; iblock < size; ++iblock) {
      auto& blocklat0 = BlockLatMan0.getBlockLat(iblock);
      auto& blocklat1 = BlockLatMan1.getBlockLat(iblock);
      if (flbcomm::isActive(count, blocklat0.getLevel(), BlockLatMan0.getMaxLevel())) {
        const auto& flagArray = BFM.getBlockField(iblock).getField(0);
        CELL0 cell0(0, blocklat0);
        CELL1 cell1(0, blocklat1);
        if constexpr (LatSet0::d == 2) {
          for (int j = blocklat0.getOverlap(); j < blocklat0.getNy() - blocklat0.getOverlap(); ++j) {
            std::size_t id = j * blocklat0.getNx() + blocklat0.getOverlap();
            for (int i = blocklat0.getOverlap(); i < blocklat0.getNx() - blocklat0.getOverlap(); ++i) {
              cell0.setId(id);
              cell1.setId(id);
              CELLDYNAMICS::Execute(flagArray[id], cell0, cell1);
              ++id;
            }
          }
        } else if constexpr (LatSet0::d == 3) {
          for (int k = blocklat0.getOverlap(); k < blocklat0.getNz() - blocklat0.getOverlap(); ++k) {
            for (int j = blocklat0.getOverlap(); j < blocklat0.getNy() - blocklat0.getOverlap(); ++j) {
              std::size_t id = k * blocklat0.getProjection()[2] + j * blocklat0.getProjection()[1] + blocklat0.getOverlap();
              for (int i = blocklat0.getOverlap(); i < blocklat0.getNx() - blocklat0.getOverlap(); ++i) {
                cell0.setId(id);
                cell1.setId(id);
                CELLDYNAMICS::Execute(flagArray[id], cell0, cell1);
                ++id;
              }
            }
          }
        }
      }
    }
  }

  template <typename CELLDYNAMICS, typename BLOCKFIELDMANAGER>
  void ApplyInnerCellDynamics(const BLOCKFIELDMANAGER& BFM) {
    int size = static_cast<int>(BlockLatMan0.getBlockLats().size());
#pragma omp parallel for num_threads(Thread_Num)
    for (int iblock = 0; iblock < size; ++iblock) {
      auto& blocklat0 = BlockLatMan0.getBlockLat(iblock);
      auto& blocklat1 = BlockLatMan1.getBlockLat(iblock);
      const auto& flagArray = BFM.getBlockField(iblock).getField(0);
      CELL0 cell0(0, blocklat0);
      CELL1 cell1(0, blocklat1);
      if constexpr (LatSet0::d == 2) {
        for (int j = blocklat0.getOverlap(); j < blocklat0.getNy() - blocklat0.getOverlap(); ++j) {
          std::size_t id = j * blocklat0.getNx() + blocklat0.getOverlap();
          for (int i = blocklat0.getOverlap(); i < blocklat0.getNx() - blocklat0.getOverlap(); ++i) {
            cell0.setId(id);
            cell1.setId(id);
            CELLDYNAMICS::Execute(flagArray[id], cell0, cell1);
            ++id;
          }
        }
      } else if constexpr (LatSet0::d == 3) {
        for (int k = blocklat0.getOverlap(); k < blocklat0.getNz() - blocklat0.getOverlap(); ++k) {
          for (int j = blocklat0.getOverlap(); j < blocklat0.getNy() - blocklat0.getOverlap(); ++j) {
            std::size_t id = k * blocklat0.getProjection()[2] + j * blocklat0.getProjection()[1] + blocklat0.getOverlap();
            for (int i = blocklat0.getOverlap(); i < blocklat0.getNx() - blocklat0.getOverlap(); ++i) {
              cell0.setId(id);
              cell1.setId(id);
              CELLDYNAMICS::Execute(flagArray[id], cell0, cell1);
              ++id;
            }
          }
        }
      }
    }
  }

  template <typename DYNAMICS>
  void ApplyInnerCellDynamics() {
    int size = static_cast<int>(BlockLatMan0.getBlockLats().size());
#pragma omp parallel for num_threads(Thread_Num)
    for (int iblock = 0; iblock < size; ++iblock) {
      auto& blocklat0 = BlockLatMan0.getBlockLat(iblock);
      auto& blocklat1 = BlockLatMan1.getBlockLat(iblock);
      CELL0 cell0(0, blocklat0);
      CELL1 cell1(0, blocklat1);
      if constexpr (LatSet0::d == 2) {
        for (int j = blocklat0.getOverlap(); j < blocklat0.getNy() - blocklat0.getOverlap(); ++j) {
          std::size_t id = j * blocklat0.getNx() + blocklat0.getOverlap();
          for (int i = blocklat0.getOverlap(); i < blocklat0.getNx() - blocklat0.getOverlap(); ++i) {
            cell0.setId(id);
            cell1.setId(id);
            DYNAMICS::apply(cell0, cell1);
            ++id;
          }
        }
      } else if constexpr (LatSet0::d == 3) {
        for (int k = blocklat0.getOverlap(); k < blocklat0.getNz() - blocklat0.getOverlap(); ++k) {
          for (int j = blocklat0.getOverlap(); j < blocklat0.getNy() - blocklat0.getOverlap(); ++j) {
            std::size_t id = k * blocklat0.getProjection()[2] + j * blocklat0.getProjection()[1] + blocklat0.getOverlap();
            for (int i = blocklat0.getOverlap(); i < blocklat0.getNx() - blocklat0.getOverlap(); ++i) {
              cell0.setId(id);
              cell1.setId(id);
              DYNAMICS::apply(cell0, cell1);
              ++id;
            }
          }
        }
      }
    }
  }

 private:
  BlockLatManager0& BlockLatMan0;
  BlockLatManager1& BlockLatMan1;
};


// dynamic block lattice, refine and coarsen based on gradient of rho
template <typename T, typename LatSet, typename TypePack>
class DynamicBlockLatticeHelper2D {
 public:
  using FIELDS = typename ExtractFieldPack<TypePack>::pack1;
  using GenericRho = typename GetGenericRhoType<T, FIELDS>::type;

  using FIELDPTRS = typename ExtractFieldPack<TypePack>::pack2;
  using ALLFIELDS = typename ExtractFieldPack<TypePack>::mergedpack;

 private:
  BlockLatticeManager<T, LatSet, TypePack>& BlockLatMan;
  BlockGeometry2D<T>& BlockGeo;
  BlockGeometryHelper2D<T>& BlockGeoHelper;
  // square norm of gradient of rho field, each BlockCell corresponds to a scalar field
  std::vector<ScalarField<T>> _GradNorm2s;
  // lattice refine threshold
  std::vector<T> _RefineTholds;
  // lattice coarsen threshold
  std::vector<T> _CoarsenTholds;
  // uer defined max refine level
  int _MaxRefineLevel;

  std::vector<T> _MaxGradNorm2s;
  // ScalarField<T> _GradNorm2F;


 public:
  DynamicBlockLatticeHelper2D(BlockLatticeManager<T, LatSet, TypePack>& blocklatman,
                              BlockGeometryHelper2D<T>& geohelper,
                              const std::vector<T>& refineth,
                              const std::vector<T>& coarsenth, int MaxRefineLevel = 2)
      : BlockLatMan(blocklatman), BlockGeo(blocklatman.getGeo()),
        BlockGeoHelper(geohelper), _RefineTholds(refineth), _CoarsenTholds(coarsenth),
        _MaxRefineLevel(MaxRefineLevel)
  // ,_GradNorm2F(BlockGeo.getBaseBlock().getN(), T(0)) {
  {
    // int minsize = std::min(_RefineTholds.size(), _CoarsenTholds.size());
    // _MaxRefineLevel = std::min(_MaxRefineLevel, minsize);
    // init gradnorm2
    for (BasicBlock<T, 2>& block : BlockGeoHelper.getBlockCells()) {
      _GradNorm2s.emplace_back(block.getN(), T(0));
      _MaxGradNorm2s.push_back(T(0));
    }
  }

  void ComputeGradNorm2();
  void UpdateMaxGradNorm2();

  bool WillRefineOrCoarsen();

  void GeoRefine(int OptProcNum, int MaxProcNum = -1, bool enforce = true);

  // field data transfer based on GeoHelper, before re-init geometry
  // pop date transfer between blocks with different level should be treated separately
  // other field data like rho and velo transfer should use Init() in BlockFieldManager
  // you should transfer pop data after other field data hs been transferred
  void PopFieldInit();


  void PopConversionFineToCoarse(const ScalarField<T>& RhoF,
                                 const VectorFieldAOS<T, LatSet::d>& VelocityF,
                                 PopulationField<T, LatSet::q>& PopsF,
                                 const BasicBlock<T, 2>& FBaseBlock,
                                 const BasicBlock<T, 2>& CBlock,
                                 const BasicBlock<T, 2>& CBaseBlock, T OmegaF);

  void PopConversionCoarseToFine(const ScalarField<T>& RhoF,
                                 const VectorFieldAOS<T, LatSet::d>& VelocityF,
                                 PopulationField<T, LatSet::q>& PopsF,
                                 const BasicBlock<T, 2>& CBaseBlock,
                                 const BasicBlock<T, 2>& FBlock,
                                 const BasicBlock<T, 2>& FBaseBlock, T OmegaC);

  // experimental
  std::vector<T>& getMaxGradNorm2s() { return _MaxGradNorm2s; }

  // gather all ScalarField<T> in _GradNorm2s to _GradNorm2F, only used for testing
  // uinform grid void UpdateGradNorm2F(); ScalarField<T>& getGradNorm2F() { return
  // _GradNorm2F; }
};
