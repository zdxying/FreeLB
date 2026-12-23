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

// field_struct.h

#pragma once

#include <cassert>

#include "data_struct/field.h"
#include "parallel/comm_plan.h"
#include "parallel/communicator.h"
#include "utils/alias.h"

#ifdef __CUDACC__
#include "data_struct/cuda_field_struct.h"
#endif


template <typename T>
class Octree;

// BlockField with communication structure
template <typename FieldType, typename FloatType, unsigned int Dim>
class BlockField : public FieldType {
 public:
  using datatype = typename FieldType::value_type;
  static constexpr unsigned int array_dim = FieldType::array_dim;
  static constexpr bool isField = FieldType::isField;

 private:
  // block(geometry) structure of the field
  Block<FloatType, Dim>& _Block;

#ifdef __CUDACC__
  using cudev_FieldType = typename FieldType::cudev_FieldType;
  using cudev_BlockFieldType = cudev::BlockField<cudev_FieldType, FloatType, Dim>;

  cudev_BlockFieldType* dev_BlockField;
#endif

 public:
  BlockField() = default;
  BlockField(Block<FloatType, Dim>& block);
  BlockField(Block<FloatType, Dim>& block, datatype initvalue);
  // copy constructor
  BlockField(const BlockField& blockF);
  // move constructor
  BlockField(BlockField&& blockF) noexcept;

  ~BlockField();

  FieldType& getFieldType() { return *this; }
  const FieldType& getFieldType() const { return *this; }

  Block<FloatType, Dim>& getBlock() { return _Block; }
  const Block<FloatType, Dim>& getBlock() const { return _Block; }

  void constructInDevice();
#ifdef __CUDACC__
  cudev_BlockFieldType* get_devObj() { return dev_BlockField; }
#endif

#ifdef MPI_ENABLED
  // Pack one communicator (all array_dim components) into a coalesced buffer.
  // all selects the wider AllMPIComm cell set.
  template <typename buffer_type>
  void packSend(std::size_t commIdx, buffer_type& buffer, std::size_t offset, bool all);
  template <typename buffer_type>
  void unpackRecv(std::size_t commIdx, const buffer_type& buffer, std::size_t offset, bool all);

  // Elements this block contributes to a cross-level message.
  std::size_t crossSendSize(const DistributedComm& comm) const {
    return flbcomm::crossSendElements(comm.Cells.size(), Dim, array_dim);
  }
  std::size_t crossRecvSize(const DistributedComm& comm) const {
    return flbcomm::crossRecvElements(comm.Cells.size(), array_dim);
  }

  // Aver (Coarse == true) and Intp (Coarse == false) pack the same layout with
  // a different per-cell conversion.
  template <bool Coarse, typename buffer_type>
  void packCrossSend(const DistributedComm& comm, buffer_type& buffer,
                     std::size_t offset);
  template <typename buffer_type>
  void unpackCrossRecv(const DistributedComm& comm, const buffer_type& buffer,
                       std::size_t offset);
#endif

  // copy assignment operator
  BlockField& operator=(const BlockField& blockF) {
    if (this != &blockF) {
      FieldType::operator=(blockF);
      _Block = blockF._Block;
    }
    return *this;
  }
  // move assignment operator
  BlockField& operator=(BlockField&& blockF) noexcept {
    if (this != &blockF) {
      FieldType::operator=(std::move(blockF));
      _Block = blockF._Block;
    }
    return *this;
  }
};

// BlockField manager with communication enabled
template <typename FieldType, typename FloatType, unsigned int Dim>
class BlockFieldManager {
 private:
  using buffer_type = ::buffer_type<typename FieldType::value_type>;

  // block fields
  std::vector<BlockField<FieldType, FloatType, Dim>> _Fields;
  // geometry generation the current _Fields was built against.  Reuse is only
  // valid while the block objects are the same live ones; a rebuild advances
  // the generation and forces a fresh set.
  std::uint64_t _fieldsGeneration = 0;
  bool canReuseFields() const {
    if (_fieldsGeneration != _BlockGeo.getGeometryGeneration()) return false;
    const auto& blocks = _BlockGeo.getBlocks();
    if (_Fields.size() != blocks.size()) return false;
    for (std::size_t i = 0; i < blocks.size(); ++i) {
      if (&_Fields[i].getBlock() != &blocks[i]) return false;
    }
    return true;
  }
  void resetFields(typename FieldType::value_type value) {
    for (auto& field : _Fields) field.Reset(value);
  }
  // blockstructure
  // obj of _BlockGeo should not be destroyed
  BlockGeometry<FloatType, Dim>& _BlockGeo;
  // MPI tag range owned by this manager: normal/all use _tagBase + 0/1,
  // scatter-add uses _tagBase + FieldScatterSlot.  Bases are allocated in
  // construction order; see flbcomm::allocateFieldTagBase().
  int _tagBase{};

#ifdef MPI_ENABLED
  // Coalesced plans for the plain normal/all exchange:
  // one message per peer.  Same ordering rule as the lattice full exchange --
  // the refs are ordered by (receiver block, sender block) -- but each manager
  // owns a tag range (_tagBase + 0/1) so that a field exchange can be in flight
  // while another field or a lattice exchange is posted.
  //
  // One plan per active depth (flbcomm::activeDepth()), like the lattice: the
  // (count) overloads use the lower entries, the unfiltered calls the last.
  std::vector<flbcomm::CommPlan<buffer_type>> _normalPlans;
  std::vector<flbcomm::CommPlan<buffer_type>> _allPlans;
  // Cross-level Aver/Intp plans, one entry per active depth.
  std::vector<flbcomm::CommPlan<buffer_type>> _averPlans;
  std::vector<flbcomm::CommPlan<buffer_type>> _intpPlans;
  std::vector<flbcomm::CommPlan<buffer_type>> _allAverPlans;
  std::vector<flbcomm::CommPlan<buffer_type>> _allIntpPlans;
  // Ghost-to-owner additive scatter plan (same-level links, reversed cells).
  std::vector<flbcomm::CommPlan<buffer_type>> _scatterPlans;
  // The stamp lives on each plan (flbcomm::CommPlan::Generation); a manager-wide
  // value would be shared by every depth and exchange, so one build would
  // vouch for plans it left untouched.
  void checkPlanGeneration(const flbcomm::CommPlan<buffer_type>& plan) const {
    flbcomm::checkPlanStamp(plan.Generation, _BlockGeo.getGeometryGeneration(),
                            "BlockFieldManager");
  }
  flbcomm::CommPlan<buffer_type>& planFor(bool all, std::size_t depth);
  flbcomm::CommPlan<buffer_type>& crossPlanFor(flbcomm::CrossMode mode, std::size_t depth);
  flbcomm::CommPlan<buffer_type>& scatterPlanFor();
  void initFieldPlan(bool all, std::size_t depth);
  void initCrossPlan(flbcomm::CrossMode mode, std::size_t depth);
  void initScatterPlan();
  void runFieldPlan(flbcomm::CommPlan<buffer_type>& plan, bool all);
  void runCrossPlan(flbcomm::CrossMode mode, std::size_t depth);
  const std::vector<DistributedComm>& crossComms(flbcomm::CrossMode mode,
                                                 std::size_t block, bool send);
  // Split form used by PostNormalCommunicate() / FinishNormalCommunicate() and
  // the All variants; the requests are the plan's, so only it has to persist.
  void postFieldPlan(flbcomm::CommPlan<buffer_type>& plan, bool all);
  void finishFieldPlan(flbcomm::CommPlan<buffer_type>& plan, bool all);
  bool _normalPosted = false;
  bool _allPosted = false;
  // The plans index into _Fields, so any rebuild invalidates them.
  void resetCommPlans() {
    _normalPlans.clear();
    _allPlans.clear();
    _averPlans.clear();
    _intpPlans.clear();
    _allAverPlans.clear();
    _allIntpPlans.clear();
    _scatterPlans.clear();
    _normalPosted = false;
    _allPosted = false;
  }
#endif

#ifdef __CUDACC__
  using cudev_FieldType = typename FieldType::cudev_FieldType;
  using cudev_BlockFieldType = cudev::BlockField<cudev_FieldType, FloatType, Dim>;
  using cudev_BlockFieldManagerType =
    cudev::BlockFieldManager<cudev_FieldType, FloatType, Dim>;

  cudev_BlockFieldType** dev_Fields = nullptr;
  cudev_BlockFieldManagerType* dev_BlockFieldManager = nullptr;
#endif

 public:
  using datatype = typename FieldType::value_type;
  using array_type = typename FieldType::array_type;
  using field_type = FieldType;
  using float_type = FloatType;
  static constexpr unsigned int dim = Dim;
  static constexpr bool isField = FieldType::isField;

  BlockFieldManager(BlockGeometry<FloatType, Dim>& blockgeometry);
  BlockFieldManager(BlockGeometry<FloatType, Dim>& blockgeometry, datatype initvalue);
  // copy constructor
  BlockFieldManager(const BlockFieldManager& blockFManager);
  // move constructor
  BlockFieldManager(BlockFieldManager&& blockFManager) noexcept;

  ~BlockFieldManager() {
#ifdef __CUDACC__
    // BlockField objects own their own dev_BlockField handles; this manager
    // owns the pointer table and the mirror object built from it.
    if (dev_BlockFieldManager) cuda_free(dev_BlockFieldManager);
    if (dev_Fields) cuda_free(dev_Fields);
#endif
  }

  BlockGeometry<FloatType, Dim>& getGeo() { return _BlockGeo; }
  const BlockGeometry<FloatType, Dim>& getGeo() const { return _BlockGeo; }

  BlockField<FieldType, FloatType, Dim>& getBlockField(int i) { return _Fields[i]; }
  const BlockField<FieldType, FloatType, Dim>& getBlockField(int i) const {
    return _Fields[i];
  }

  std::vector<BlockField<FieldType, FloatType, Dim>>& getBlockFields() { return _Fields; }
  const std::vector<BlockField<FieldType, FloatType, Dim>>& getBlockFields() const {
    return _Fields;
  }

  std::size_t size() const { return _Fields.size(); }

  // get block field with block id
  BlockField<FieldType, FloatType, Dim>* findBlockField(int blockid);

  void InitDeviceData();

#ifdef __CUDACC__
  void copyToDevice() {
    for (auto& field : _Fields) field.copyToDevice();
  }
  void copyToHost() {
    for (auto& field : _Fields) field.copyToHost();
  }
  cudev_BlockFieldType** get_devptr() { return dev_Fields; }
  cudev_BlockFieldManagerType* get_devObj() { return dev_BlockFieldManager; }
  void constructInDevice();
  // rebuild the block-field pointer table and the mirror object from _Fields
  void refreshDeviceObject() {
    if (dev_Fields) cuda_free(dev_Fields);
    if (dev_BlockFieldManager) cuda_free(dev_BlockFieldManager);
    dev_Fields = nullptr;
    dev_BlockFieldManager = nullptr;
    InitDeviceData();
  }
#endif


  void InitAndComm();
  void InitAndComm(datatype initvalue);
  void InitAndComm(BlockGeometryHelper<FloatType, Dim>& GeoHelper);
  void InitAndComm(BlockGeometryHelper<FloatType, Dim>& GeoHelper, datatype initvalue);
  // pure init
  void Init();
  // pure init with initvalue
  void Init(datatype initvalue);
  void NonFieldInit(datatype initvalue);
  // this assumes that the BlockGeo is already initialized
  void Init(BlockGeometryHelper<FloatType, Dim>& GeoHelper);
  // init with initvalue and data transfer
  void Init(BlockGeometryHelper<FloatType, Dim>& GeoHelper, datatype initvalue);
  // init with initvalue and data transfer
  template <typename FlagFieldType, typename Func>
  void InitCopy(BlockGeometryHelper<FloatType, Dim>& GeoHelper, datatype initvalue,
                const BlockFieldManager<FlagFieldType, FloatType, Dim>& FlagFManager,
                std::uint8_t flag, const Func& func);

  // construct new field with Geohelper and copy data from old field, then swap
  void FieldDataTransfer(BlockGeometryHelper<FloatType, Dim>& GeoHelper,
                         std::vector<BlockField<FieldType, FloatType, Dim>>& NewFields);

  // construct new field with Geohelper and transfer with average, then swap
  void FieldDataCopyTransfer(
    BlockGeometryHelper<FloatType, Dim>& GeoHelper,
    std::vector<BlockField<FieldType, FloatType, Dim>>& NewFields);

  template <typename LatSet>
  void SetupBoundary(const AABB<FloatType, Dim>& block, datatype bdvalue);

  template <typename LatSet>
  void SetupBoundary(datatype fromvalue, datatype voidvalue, datatype bdvalue);

  void ReadOctree(Octree<FloatType>* tree, datatype stlflag);

  // for flag field, clean lonely flags after reading from octree/stl
  // this should be called after ReadOctree and before SetupBoundary
  // so at this time it is supposed that there are only 2 kinds of flags: void(1) and stl(2)
  // lonelyth is the threshold when cell has less than lonelyth neighbors of the same flag
  // each lonely cell will be set to voidflag after all cells have been checked
  // if recursive is true, the process will be repeated until no lonely cell is found
  template <typename LatSet>
  void CleanLonelyFlags(std::uint8_t flag = std::uint8_t(2), std::uint8_t voidflag = std::uint8_t(1), 
    unsigned int lonelyth = 2, bool recursive = true);


  template <typename Func>
  void forEachField(const Func& func);

  void InitValue(datatype initvalue);

  template <typename Func>
  void forEach(const Func& func);

  template <typename Func>
  void forEachOwned(const Func& func);


  template <typename Func, typename Func1>
  void forEach_TransFlag(const Func& func, const Func1& func1);

  // call forEach(AABBs, [&](FieldType& field, std::size_t id){});
  template <typename Func>
  void forEach(const AABB<FloatType, Dim>& AABBs, const Func& func);

  // call forEach(AABBs, FlagFManager, flag, [&](FieldType& field, std::size_t id){});
  template <typename FlagFieldType, typename Func>
  void forEach(const AABB<FloatType, Dim>& AABBs,
               const BlockFieldManager<FlagFieldType, FloatType, Dim>& FlagFManager,
               std::uint8_t flag, const Func& func);

  // call forEach(FlagFManager, flag, [&](FieldType& field, std::size_t id){});
  template <typename FlagFieldType, typename Func>
  void forEach(const BlockFieldManager<FlagFieldType, FloatType, Dim>& FlagFManager,
               std::uint8_t flag, const Func& func);

  // call forEach(FlagFManager, [&](FieldType& field, std::size_t id){});
  template <typename FieldTypeX, typename Func>
  void forEach(const BlockFieldManager<FieldTypeX, FloatType, Dim>& BlockFM, const Func& func);

  // ------ communication ------

#ifdef MPI_ENABLED

  void MPIAverCommunicate();
  void MPIIntpCommunicate();

  void MPINormalCommunicate(std::int64_t count);
  void MPIAverCommunicate(std::int64_t count);
  void MPIIntpCommunicate(std::int64_t count);

  void AllMPIAverCommunicate();
  void AllMPIIntpCommunicate();

  void AllMPINormalCommunicate(std::int64_t count);
  void AllMPIAverCommunicate(std::int64_t count);
  void AllMPIIntpCommunicate(std::int64_t count);

#endif

  // Split form of the plain exchange.  Post packs the send buffers and posts
  // the non-blocking messages; Finish waits and unpacks.  Anything that does
  // not touch this field may run between them.  The two calls must not be
  // interleaved with another exchange on the same manager.
  void PostNormalCommunicate();
  void FinishNormalCommunicate();
  void PostNormalCommunicate(std::int64_t count);
  void FinishNormalCommunicate(std::int64_t count);
  void PostAllNormalCommunicate();
  void FinishAllNormalCommunicate();

  void NormalCommunicate();
  void AverCommunicate();
  void IntpCommunicate();
  void Communicate();

  // Ghost-to-owner additive scatter: each block's halo cells are added into
  // the owner cell in the neighbouring block, and the halo is cleared so a
  // repeated call is a no-op.  Used for per-step fluxes such as CA::EXCESSC.
  void NormalScatterAddCommunicate();

  void NormalCommunicate(std::int64_t count);
  void AverCommunicate(std::int64_t count);
  void IntpCommunicate(std::int64_t count);
  void Communicate(std::int64_t count);

  void AllNormalCommunicate();
  void AllAverCommunicate();
  void AllIntpCommunicate();
  void AllCommunicate();

  void AllNormalCommunicate(std::int64_t count);
  void AllAverCommunicate(std::int64_t count);
  void AllIntpCommunicate(std::int64_t count);
  void AllCommunicate(std::int64_t count);

// copy assignment operator
  BlockFieldManager& operator=(const BlockFieldManager& blockFManager) {
    if (this != &blockFManager) {
      _Fields = blockFManager._Fields;
      _BlockGeo = blockFManager._BlockGeo;
      _fieldsGeneration = blockFManager._fieldsGeneration;
    }
#ifdef MPI_ENABLED
    resetCommPlans();
#endif
#ifdef __CUDACC__
    refreshDeviceObject();
#endif
    return *this;
  }
  // move assignment operator
  BlockFieldManager& operator=(BlockFieldManager&& blockFManager) noexcept {
    if (this != &blockFManager) {
      _Fields = std::move(blockFManager._Fields);
      _BlockGeo = blockFManager._BlockGeo;
      _fieldsGeneration = blockFManager._fieldsGeneration;
    }
#ifdef MPI_ENABLED
    resetCommPlans();
#endif
#ifdef __CUDACC__
    refreshDeviceObject();
#endif
    return *this;
  }
};


// vector of Genericvector
template <typename T>
class GenericvectorManager {
 private:
  // generic vectors
  std::vector<Genericvector<T>> _vectors;

 public:
  using datatype = T;
  using array_type = Genericvector<T>;

  GenericvectorManager() = default;
  GenericvectorManager(std::size_t size) : _vectors(size) {}
  GenericvectorManager(std::size_t size, T initvalue) : _vectors(size, initvalue) {}
  template <typename FLAGFM, typename FLAGTYPE>
  GenericvectorManager(std::size_t size, FLAGFM& FlagFM, FLAGTYPE Flag,
                       std::string name = "GenericvectorManager")
      : _vectors(size) {
    Init(FlagFM, Flag);
    // get vector info
    std::size_t sumsize{};
    for (auto& vec : _vectors) {
      sumsize += vec.size();
    }
    std::cout << "[" << name << "Num of indices]: " << sumsize << std::endl;
  }
  // copy constructor
  GenericvectorManager(const GenericvectorManager& vecManager)
      : _vectors(vecManager._vectors) {}
  // move constructor
  GenericvectorManager(GenericvectorManager&& vecManager) noexcept
      : _vectors(std::move(vecManager._vectors)) {}
  // copy assignment operator
  GenericvectorManager& operator=(const GenericvectorManager& vecManager) {
    if (this != &vecManager) {
      _vectors = vecManager._vectors;
    }
    return *this;
  }
  // move assignment operator
  GenericvectorManager& operator=(GenericvectorManager&& vecManager) noexcept {
    if (this != &vecManager) {
      _vectors = std::move(vecManager._vectors);
    }
    return *this;
  }

  ~GenericvectorManager() = default;

  void Init(std::size_t size) { _vectors.resize(size); }

  // init using flags
  template <typename FLAGFM, typename FLAGTYPE>
  void Init(FLAGFM& FlagFM, FLAGTYPE Flag) {
    FlagFM.forEachField([&](auto& blockfield) {
      auto& block = blockfield.getBlock();
      auto& VecIds = getvector(block.getBlockId()).getvector();
      block.forEach([&](std::size_t id) {
        if (util::isFlag(blockfield.get(id), Flag)) {
          VecIds.push_back(id);
        }
      });
    });
  }

  Genericvector<T>& getvector(int i) { return _vectors[i]; }
  const Genericvector<T>& getvector(int i) const { return _vectors[i]; }

  std::vector<Genericvector<T>>& getallvectors() { return _vectors; }
  const std::vector<Genericvector<T>>& getallvectors() const { return _vectors; }

  std::vector<std::vector<T>*> getallvectorptrs() const {
    std::vector<std::vector<T>*> vecptrs;
    for (auto& vec : _vectors) {
      vecptrs.push_back(&vec.getvector());
    }
    return vecptrs;
  }
};