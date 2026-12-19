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

// communicator.h

#pragma once

#include <deque>
#include <vector>

#include "utils/nbr_direction.h"
#include "parallel/mpi_manager.h"
#include "parallel/link_key.h"
#include "utils/alias.h"
// getIntpWeight<T, Dim>() interpolation weights (also used by data_struct/field.h)
#include "data_struct/interpolation.h"
#include "lbm/lattice_set.h"
#include "xcore/src/util/assert.h"

#ifdef __CUDACC__
#include "utils/cuda_device.h"
#endif


// NbrDirection lives in utils/nbr_direction.h (geometry-level concept)

inline NbrDirection getOpposite(NbrDirection direction) {
  std::uint8_t opp{};
  if (util::isFlag(direction, NbrDirection::XN)) {
    opp |= NbrDirection::XP;
  } else if (util::isFlag(direction, NbrDirection::XP)) {
    opp |= NbrDirection::XN;
  }
  if (util::isFlag(direction, NbrDirection::YN)) {
    opp |= NbrDirection::YP;
  } else if (util::isFlag(direction, NbrDirection::YP)) {
    opp |= NbrDirection::YN;
  }
  if (util::isFlag(direction, NbrDirection::ZN)) {
    opp |= NbrDirection::ZP;
  } else if (util::isFlag(direction, NbrDirection::ZP)) {
    opp |= NbrDirection::ZN;
  }
  return static_cast<NbrDirection>(opp);
}

// Experimental: direction classification for the CommMode::Partial exchange
// only.  Full/All do not use it, and the per-block tables are materialized
// lazily only when Partial is actually requested.
namespace flbexperimental {

// find pop directions to be reconstructed after streaming
template <typename LatSet>
void getCommPopDir(NbrDirection direction, std::vector<unsigned int>& commdirection) {
  commdirection.clear();
  if (util::isFlag(direction, NbrDirection::NONE)) {
    std::cerr << "[getCommPopDir] Error: no neighbor direction" << std::endl;
    exit(1);
  }
  // for(unsigned int i = 1; i < LatSet::q; ++i) {
  //   commdirection.push_back(i);
  // }
  // x - direction
  if (util::isFlag(direction, NbrDirection::XN)) {
    // find which Vector<int, LatSet::d> c[0] are NOT positive and erase them
    for (unsigned int i = 0; i < LatSet::q; ++i) {
      if (latset::c<LatSet>(i)[0] > 0) {
        commdirection.push_back(i);
        // commdirection.erase(std::remove(commdirection.begin(), commdirection.end(), i), commdirection.end());
      }
    }
  } else if (util::isFlag(direction, NbrDirection::XP)) {
    // find which Vector<int, LatSet::d> c[0] are NOT negative and erase them
    for (unsigned int i = 0; i < LatSet::q; ++i) {
      if (latset::c<LatSet>(i)[0] < 0) {
        commdirection.push_back(i);
        // commdirection.erase(std::remove(commdirection.begin(), commdirection.end(), i), commdirection.end());
      }
    }
  }
  // y - direction
  if (util::isFlag(direction, NbrDirection::YN)) {
    // find which Vector<int, LatSet::d> c[1] are NOT positive and erase them
    for (unsigned int i = 0; i < LatSet::q; ++i) {
      if (latset::c<LatSet>(i)[1] > 0) {
        // avoid repeated direction
        if (std::find(commdirection.begin(), commdirection.end(), i) == commdirection.end()) {
          commdirection.push_back(i);
        }
        // commdirection.erase(std::remove(commdirection.begin(), commdirection.end(), i), commdirection.end());
      }
    }
  } else if (util::isFlag(direction, NbrDirection::YP)) {
    // find which Vector<int, LatSet::d> c[1] are NOT negative and erase them
    for (unsigned int i = 0; i < LatSet::q; ++i) {
      if (latset::c<LatSet>(i)[1] < 0) {
        // avoid repeated direction
        if (std::find(commdirection.begin(), commdirection.end(), i) == commdirection.end()) {
          commdirection.push_back(i);
        }
        // commdirection.erase(std::remove(commdirection.begin(), commdirection.end(), i), commdirection.end());
      }
    }
  }
  // z - direction
  if constexpr (LatSet::d == 3) {
    if (util::isFlag(direction, NbrDirection::ZN)) {
      // find which Vector<int, LatSet::d> c[2] are NOT positive and erase them
      for (unsigned int i = 0; i < LatSet::q; ++i) {
        if (latset::c<LatSet>(i)[2] > 0) {
        // avoid repeated direction
        if (std::find(commdirection.begin(), commdirection.end(), i) == commdirection.end()) {
          commdirection.push_back(i);
        }
          // commdirection.erase(std::remove(commdirection.begin(), commdirection.end(), i), commdirection.end());
        }
      }
    } else if (util::isFlag(direction, NbrDirection::ZP)) {
      // find which Vector<int, LatSet::d> c[2] are NOT negative and erase them
      for (unsigned int i = 0; i < LatSet::q; ++i) {
        if (latset::c<LatSet>(i)[2] < 0) {
        // avoid repeated direction
        if (std::find(commdirection.begin(), commdirection.end(), i) == commdirection.end()) {
          commdirection.push_back(i);
        }
          // commdirection.erase(std::remove(commdirection.begin(), commdirection.end(), i), commdirection.end());
        }
      }
    }
  }
  // remove repeated direction
  std::sort(commdirection.begin(), commdirection.end());
  commdirection.erase(std::unique(commdirection.begin(), commdirection.end()), commdirection.end());
}

}  // namespace flbexperimental

// find pop directions crossing every axis flagged in `direction`, taking the
// sign of each flag: a face mask has one axis, for which this equals
// flbexperimental::getCommPopDir; an edge or corner mask needs this intersection, not the union
// getCommPopDir accumulates (a union would overwrite the axis-aligned
// directions of the same cell with the diagonal partner's values).
template <typename LatSet>
void getPeriodicPopDir(NbrDirection direction, std::vector<unsigned int>& commdirection) {
  commdirection.clear();
  if (util::isFlag(direction, NbrDirection::NONE)) {
    std::cerr << "[getPeriodicPopDir] Error: no neighbor direction" << std::endl;
    exit(1);
  }
  for (unsigned int i = 0; i < LatSet::q; ++i) {
    bool crossed = true;
    bool masked = false;
    for (unsigned int a = 0; a < LatSet::d; ++a) {
      const std::uint8_t neg = std::uint8_t(1) << (2 * a);
      const std::uint8_t pos = std::uint8_t(2) << (2 * a);
      const int c = latset::c<LatSet>(i)[a];
      if (util::isFlag(static_cast<std::uint8_t>(direction), neg)) {
        masked = true;
        crossed = crossed && c > 0;
      } else if (util::isFlag(static_cast<std::uint8_t>(direction), pos)) {
        masked = true;
        crossed = crossed && c < 0;
      }
    }
    if (masked && crossed) commdirection.push_back(i);
  }
}

// refer to int BasicBlock<T, D>::whichCorner()
template <unsigned int D>
NbrDirection getCornerNbrDirection(int corner) {
  if (corner == -1) {
    return NbrDirection::NONE;
  }
  std::uint8_t direction{};
  if constexpr (D == 2) {
    if (corner == 0) {
      direction |= NbrDirection::XN | NbrDirection::YN;
    } else if (corner == 1) {
      direction |= NbrDirection::XP | NbrDirection::YN;
    } else if (corner == 2) {
      direction |= NbrDirection::XN | NbrDirection::YP;
    } else if (corner == 3) {
      direction |= NbrDirection::XP | NbrDirection::YP;
    }
  } else if constexpr (D == 3) {
    if (corner == 0) {
      direction |= NbrDirection::XN | NbrDirection::YN | NbrDirection::ZN;
    } else if (corner == 1) {
      direction |= NbrDirection::XP | NbrDirection::YN | NbrDirection::ZN;
    } else if (corner == 2) {
      direction |= NbrDirection::XN | NbrDirection::YP | NbrDirection::ZN;
    } else if (corner == 3) {
      direction |= NbrDirection::XP | NbrDirection::YP | NbrDirection::ZN;
    } else if (corner == 4) {
      direction |= NbrDirection::XN | NbrDirection::YN | NbrDirection::ZP;
    } else if (corner == 5) {
      direction |= NbrDirection::XP | NbrDirection::YN | NbrDirection::ZP;
    } else if (corner == 6) {
      direction |= NbrDirection::XN | NbrDirection::YP | NbrDirection::ZP;
    } else if (corner == 7) {
      direction |= NbrDirection::XP | NbrDirection::YP | NbrDirection::ZP;
    }
  }
  return static_cast<NbrDirection>(direction);
}

// refer to int BasicBlock<T, D>::whichEdge()
template <unsigned int D>
NbrDirection getEdgeNbrDirection(int edge) {
  if (edge == -1) {
    return NbrDirection::NONE;
  }
  std::uint8_t direction{};
  if constexpr (D == 2) {
    if (edge == 0) {
      direction |= NbrDirection::XN;
    } else if (edge == 1) {
      direction |= NbrDirection::XP;
    } else if (edge == 2) {
      direction |= NbrDirection::YN;
    } else if (edge == 3) {
      direction |= NbrDirection::YP;
    }
  } else if constexpr (D == 3) {
    if (edge == 0) {
      direction |= NbrDirection::XN | NbrDirection::YN;
    } else if (edge == 1) {
      direction |= NbrDirection::XP | NbrDirection::YN;
    } else if (edge == 2) {
      direction |= NbrDirection::XN | NbrDirection::YP;
    } else if (edge == 3) {
      direction |= NbrDirection::XP | NbrDirection::YP;
    } else if (edge == 4) {
      direction |= NbrDirection::XN | NbrDirection::ZN;
    } else if (edge == 5) {
      direction |= NbrDirection::XP | NbrDirection::ZN;
    } else if (edge == 6) {
      direction |= NbrDirection::XN | NbrDirection::ZP;
    } else if (edge == 7) {
      direction |= NbrDirection::XP | NbrDirection::ZP;
    } else if (edge == 8) {
      direction |= NbrDirection::YN | NbrDirection::ZN;
    } else if (edge == 9) {
      direction |= NbrDirection::YP | NbrDirection::ZN;
    } else if (edge == 10) {
      direction |= NbrDirection::YN | NbrDirection::ZP;
    } else if (edge == 11) {
      direction |= NbrDirection::YP | NbrDirection::ZP;
    }
  }
  return static_cast<NbrDirection>(direction);
}

// refer to int BasicBlock<T, D>::whichFace()
inline NbrDirection getFaceNbrDirection(int face) {
  if (face == -1) {
    return NbrDirection::NONE;
  }
  std::uint8_t direction{};

  if (face == 0) {
    direction |= NbrDirection::XN;
  } else if (face == 1) {
    direction |= NbrDirection::XP;
  } else if (face == 2) {
    direction |= NbrDirection::YN;
  } else if (face == 3) {
    direction |= NbrDirection::YP;
  } else if (face == 4) {
    direction |= NbrDirection::ZN;
  } else if (face == 5) {
    direction |= NbrDirection::ZP;
  }
  return static_cast<NbrDirection>(direction);
}

// input two AABB should have no intersection
// not correct for now, may be removed
template <typename T, unsigned int D>
NbrDirection getNbrDirection(const AABB<T, D>& refAABB, const AABB<T, D>& nbrAABB) {
  std::uint8_t direction{};
  // NbrDirection direction_ = NbrDirection::NONE;

  const Vector<T, D>& refcenter = refAABB.getCenter();
  const Vector<T, D>& nbrcenter = nbrAABB.getCenter();
  const Vector<T, D>& refextension = refAABB.getExtension();
  const Vector<T, D>& nbrextension = nbrAABB.getExtension();
  const Vector<T, D> diff = nbrcenter - refcenter;
  const Vector<T, D> absdiff = diff.getabs();
  const Vector<T, D> ext = (refextension + nbrextension) / T{2};
  
  constexpr T epsilon = std::numeric_limits<T>::epsilon();
  // check if is neighbor
  for (unsigned int i = 0; i < D; ++i) {
    if (absdiff[i] > ext[i] + epsilon) {
      return NbrDirection::NONE;
    }
  }

  if (diff[0] < -epsilon) {
    direction |= NbrDirection::XN;
  } else if (diff[0] > epsilon){
    direction |= NbrDirection::XP;
  }
  if (diff[1] < -epsilon) {
    direction |= NbrDirection::YN;
  } else if (diff[1] > epsilon){
    direction |= NbrDirection::YP;
  }

  if constexpr (D == 3) {
    if (diff[2] < -epsilon) {
      direction |= NbrDirection::ZN;
    } else if (diff[2] > epsilon){
      direction |= NbrDirection::ZP;
    }
  }

  return static_cast<NbrDirection>(direction);
}

inline std::vector<int> getCornerIdxFromNbr(std::vector<std::size_t>& cornerId, const std::vector<std::size_t>& allcornerIdx, const std::vector<NbrDirection>& nbrdirs) {
  std::vector<int> corners{};
  const int size = allcornerIdx.size();
  cornerId.clear();
  // 2d
  constexpr std::uint8_t xnyn = NbrDirection::XN | NbrDirection::YN;
  constexpr std::uint8_t xpyn = NbrDirection::XP | NbrDirection::YN;
  constexpr std::uint8_t xnyp = NbrDirection::XN | NbrDirection::YP;
  constexpr std::uint8_t xpyp = NbrDirection::XP | NbrDirection::YP;

  // 3d
  constexpr std::uint8_t xnynzn = NbrDirection::XN | NbrDirection::YN | NbrDirection::ZN;
  constexpr std::uint8_t xpynzn = NbrDirection::XP | NbrDirection::YN | NbrDirection::ZN;
  constexpr std::uint8_t xnypzn = NbrDirection::XN | NbrDirection::YP | NbrDirection::ZN;
  constexpr std::uint8_t xpypzn = NbrDirection::XP | NbrDirection::YP | NbrDirection::ZN;

  constexpr std::uint8_t xnynzp = NbrDirection::XN | NbrDirection::YN | NbrDirection::ZP;
  constexpr std::uint8_t xpynzp = NbrDirection::XP | NbrDirection::YN | NbrDirection::ZP;
  constexpr std::uint8_t xnypzp = NbrDirection::XN | NbrDirection::YP | NbrDirection::ZP;
  constexpr std::uint8_t xpypzp = NbrDirection::XP | NbrDirection::YP | NbrDirection::ZP;

  // collect all nbr directions
  std::uint8_t flag{};
  for (const auto& dir : nbrdirs) flag |= dir;

  if (size == 4) {
    // 2d
    if (util::isFlag(flag, xnyn)) {cornerId.push_back(allcornerIdx[0]); corners.push_back(0);}
    if (util::isFlag(flag, xpyn)) {cornerId.push_back(allcornerIdx[1]); corners.push_back(1);}
    if (util::isFlag(flag, xnyp)) {cornerId.push_back(allcornerIdx[2]); corners.push_back(2);}
    if (util::isFlag(flag, xpyp)) {cornerId.push_back(allcornerIdx[3]); corners.push_back(3);}
  } else if (size == 8) {
    // 3d
    if (util::isFlag(flag, xnynzn)) {cornerId.push_back(allcornerIdx[0]); corners.push_back(0);}
    if (util::isFlag(flag, xpynzn)) {cornerId.push_back(allcornerIdx[1]); corners.push_back(1);}
    if (util::isFlag(flag, xnypzn)) {cornerId.push_back(allcornerIdx[2]); corners.push_back(2);}
    if (util::isFlag(flag, xpypzn)) {cornerId.push_back(allcornerIdx[3]); corners.push_back(3);}
    if (util::isFlag(flag, xnynzp)) {cornerId.push_back(allcornerIdx[4]); corners.push_back(4);}
    if (util::isFlag(flag, xpynzp)) {cornerId.push_back(allcornerIdx[5]); corners.push_back(5);}
    if (util::isFlag(flag, xnypzp)) {cornerId.push_back(allcornerIdx[6]); corners.push_back(6);}
    if (util::isFlag(flag, xpypzp)) {cornerId.push_back(allcornerIdx[7]); corners.push_back(7);}
  }
  return corners;
}


// a generalized (send-recv) cell map for inter-block communication for both shared and distributed memory
// to define the communication for one block, multiple BasicComm should be used for different neighbor blocks
// BasicComm is based on geometry, streaming direction is not contained here(needs <LatSet>)
// this is enough for normal communication and full direction Pop communication
template <typename T, unsigned int D>
struct BasicComm {
  // send / recv cells
  std::vector<std::size_t> Cells;
  // recv / send rank
  int TargetRank;
  // recv / send block ptr
  Block<T, D>* TargetBlock;
  // recv / send block id
  int TargetBlockId;
  // neighbor direction
  NbrDirection Direction;

  BasicComm(Block<T, D>* block) : TargetRank(-1), TargetBlock(block), TargetBlockId(block->getBlockId()), Direction(NbrDirection::NONE) {}
  BasicComm(int rank, int blockid) : TargetRank(rank), TargetBlock(nullptr), TargetBlockId(blockid), Direction(NbrDirection::NONE) {}
};

// a collection of BasicComm for one block
template <typename T, unsigned int D>
struct BasicCommSet {
  // LatticeComm keeps a reference to the BasicComm it wraps, so the storage
  // must not move elements when a new comm is appended.  A deque guarantees
  // that references stay valid; a vector would dangle on reallocation.
  std::deque<BasicComm<T, D>> Sends;
  std::deque<BasicComm<T, D>> Recvs;

  // find the BasicComm with the given BlockId
  const BasicComm<T, D>& getSendComm(int BlockId) const { 
    for (const auto& comm : Sends) {
      if (comm.TargetBlockId == BlockId) return comm;
    }
    ERROR_MESSAGE("no SendComm with BlockId " + std::to_string(BlockId));
  }
  const BasicComm<T, D>& getRecvComm(int BlockId) const { 
    for (const auto& comm : Recvs) {
      if (comm.TargetBlockId == BlockId) return comm;
    }
    ERROR_MESSAGE("no RecvComm with BlockId " + std::to_string(BlockId));
  }

};


// specialized communication for blocklattice
// which is not neccessary in BlockLatticeManager
template <typename T, typename LatSet, typename TypePack>
class BlockLattice;

template <typename LatSet, typename TypePack>
struct LatticeComm {
  using T = typename LatSet::FloatType;
  // block send to or recv from
  const BlockLattice<T, LatSet, TypePack>& TargetLattice;
  const BasicComm<T, LatSet::d>& Comm;
  // for streaming fields like populations
  std::vector<unsigned int> StreamDirections;
  // index of the paired LatticeComm in the target block's LatticeCommSet::Sends.
  // The block id alone does not identify the partner: one block pair can carry
  // two periodic pairs (x and y) and therefore several sends to the same id.
  int SendCommIndex = -1;

  LatticeComm(BlockLattice<T, LatSet, TypePack>& blat,
               BasicComm<T, LatSet::d>& blockcomm)
      : TargetLattice(blat), Comm(blockcomm) {}
};
// a collection of LatticeComm
template <typename LatSet, typename TypePack>
struct LatticeCommSet {
  std::vector<LatticeComm<LatSet, TypePack>> Sends;
  std::vector<LatticeComm<LatSet, TypePack>> Recvs;

  // find the LatticeComm with the given BlockId.  Returns the first match, so
  // it cannot identify a partner when one block pair carries several comms;
  // use LatticeComm::SendCommIndex for that.
  const LatticeComm<LatSet, TypePack>& getSendComm(int BlockId) const {
    for (const auto& comm : Sends) {
      if (comm.Comm.TargetBlockId == BlockId) return comm;
    }
    std::cerr << "[LatticeCommSet]: no SendComm with BlockId " << BlockId << std::endl;
    exit(-1);
  }
  const LatticeComm<LatSet, TypePack>& getRecvComm(int BlockId) const {
    for (const auto& comm : Recvs) {
      if (comm.Comm.TargetBlockId == BlockId) return comm;
    }
    std::cerr << "[LatticeCommSet]: no RecvComm with BlockId " << BlockId << std::endl;
    exit(-1);
  }
};


// --------------
// new communication structure
// --------------

// communication structure for shared memory
struct SharedComm {
  // indices of send and recv cells: 
  // normal: Scell0, Rcell0; Scell1, Rcell1, ...
  // average/interpolation: Scell00, Scell01, ..., Rcell0; ...
  std::vector<std::size_t> SendRecvCells;
  // nbr send block id
  int SendBlockId;
  // neighbor direction
  NbrDirection Direction;

  SharedComm(int blockid) : SendBlockId(blockid), Direction(NbrDirection::NONE) {}

  void setRecvSendIdx(const std::vector<std::size_t>& recvs, const std::vector<std::size_t>& sends) {
    const std::size_t RecvCellNum = recvs.size();
    if (RecvCellNum == 0 || sends.size() == 0) {
      std::cerr << "[SharedComm]: recvs or sends size is 0" << std::endl;
      exit(-1);
    }
    SendRecvCells.clear();
    if (RecvCellNum == sends.size()) {
      SendRecvCells.reserve(RecvCellNum * 2);
      for (std::size_t i = 0; i < RecvCellNum; ++i) {
        SendRecvCells.push_back(sends[i]);
        SendRecvCells.push_back(recvs[i]);
      }
    } else if (RecvCellNum * 4 == sends.size()) {
      SendRecvCells.reserve(RecvCellNum * 5);
      for (std::size_t i = 0; i < RecvCellNum; ++i) {
        SendRecvCells.insert(SendRecvCells.end(), sends.begin() + i*4, sends.begin() + (i+1)*4);
        SendRecvCells.push_back(recvs[i]);
      }
    } else if (RecvCellNum * 8 == sends.size()) {
      SendRecvCells.reserve(RecvCellNum * 9);
      for (std::size_t i = 0; i < RecvCellNum; ++i) {
        SendRecvCells.insert(SendRecvCells.end(), sends.begin() + i*8, sends.begin() + (i+1)*8);
        SendRecvCells.push_back(recvs[i]);
      }
    } else {
      std::cerr << "[SharedComm]: recvs and sends size not match" << std::endl;
      exit(-1);
    }
  }

  void getSendvector(std::vector<std::size_t>& sends) const {
    const std::size_t RecvCellNum = SendRecvCells.size() / 2;
    sends.clear();
    sends.reserve(RecvCellNum);
    for (std::size_t i = 0; i < RecvCellNum; ++i) {
      sends.push_back(SendRecvCells[i*2]);
    }
  }
  void getRecvvector(std::vector<std::size_t>& recvs) const {
    const std::size_t RecvCellNum = SendRecvCells.size() / 2;
    recvs.clear();
    recvs.reserve(RecvCellNum);
    for (std::size_t i = 0; i < RecvCellNum; ++i) {
      recvs.push_back(SendRecvCells[i*2+1]);
    }
  }
};

// communication structure for distributed memory
struct DistributedComm {
  // indices of recv / send cells: 
  std::vector<std::size_t> Cells;
  // send / recv rank
  int TargetRank;
  // send / recv block id; also the peer block in the plan's LinkKey
  int TargetBlockId;
  // neighbor direction (experimental: consumed only by CommMode::Partial
  // direction classification; Full/All do not use it)
  NbrDirection Direction;
  // Stable order of this link inside a coalesced plan.  The sender and the
  // receiver derive it from the receiver's block ids and link kind/index, so
  // the refs can be packed in the same order without exchanging it.
  flbcomm::LinkKey Order{};

  DistributedComm(int rank, int blockid) : TargetRank(rank), TargetBlockId(blockid), Direction(NbrDirection::NONE) {}
};

// a simple collection of SharedComm for one block
struct SharedCommSet {
  // revc from same level blocks
  std::vector<SharedComm> Comms;
  // revc from level+1 blocks
  std::vector<SharedComm> AverComm;
  // revc from level-1 blocks
  std::vector<SharedComm> IntpComm;
};

// a collection of DistributedComm for one block
struct DistributedCommSet
{
  std::vector<DistributedComm> Recvs;
  std::vector<DistributedComm> Sends;

  std::vector<DistributedComm> AverRecvs;
  std::vector<DistributedComm> AverSends;

  std::vector<DistributedComm> IntpRecvs;
  std::vector<DistributedComm> IntpSends;
};


// a collection of all kinds of communicators for one block
struct Communicator {
  // shared communicators
  // first layer of overlapped cells' communicator, from inside to outside
  SharedCommSet Comm;
  // all overlapped cells' communicator
  SharedCommSet AllComm;
  
#ifdef MPI_ENABLED
  // MPI rank
  int _Rank;
  // first layer of overlapped cells' MPI communicator, from inside to outside
  DistributedCommSet MPIComm;
  // all overlapped cells' MPI communicator
  DistributedCommSet AllMPIComm;
  // Experimental: direction-filtered MPI links for CommMode::Partial only.
  std::vector<DistributedComm> DirRecvs;
  // Experimental: direction-filtered MPI links for CommMode::Partial only.
  std::vector<DistributedComm> DirSends;
#endif
};


template <typename FloatType, unsigned int Dim, typename ArrayType>
typename ArrayType::value_type getAverage(const ArrayType& Arr, std::size_t id,
                                          const std::vector<std::size_t>& src) {
  using datatype = typename ArrayType::value_type;
  datatype Aver = datatype{};
  if constexpr (Dim == 2) {
    Aver = (Arr[src[id]] + Arr[src[id+1]] + Arr[src[id+2]] + Arr[src[id+3]]) * FloatType(0.25);
  } else if constexpr (Dim == 3) {
    Aver = (Arr[src[id  ]] + Arr[src[id+1]] + Arr[src[id+2]] + Arr[src[id+3]] + Arr[src[id+4]] +
            Arr[src[id+5]] + Arr[src[id+6]] + Arr[src[id+7]]) * FloatType(0.125);
  }
  return Aver;
}

template <unsigned int D, typename FloatType, unsigned int Dim, typename ArrayType>
typename ArrayType::value_type getInterpolation(const ArrayType& Arr, std::size_t id,
                                                const std::vector<std::size_t>& src) {
  using datatype = typename ArrayType::value_type;
  datatype Intp = datatype{};
  if constexpr (Dim == 2) {
    Intp = Arr[src[id  ]] * getIntpWeight<FloatType, Dim>()[D][0] +
           Arr[src[id+1]] * getIntpWeight<FloatType, Dim>()[D][1] +
           Arr[src[id+2]] * getIntpWeight<FloatType, Dim>()[D][2] +
           Arr[src[id+3]] * getIntpWeight<FloatType, Dim>()[D][3];
  } else if constexpr (Dim == 3) {
    Intp = Arr[src[id  ]] * getIntpWeight<FloatType, Dim>()[D][0] +
           Arr[src[id+1]] * getIntpWeight<FloatType, Dim>()[D][1] +
           Arr[src[id+2]] * getIntpWeight<FloatType, Dim>()[D][2] +
           Arr[src[id+3]] * getIntpWeight<FloatType, Dim>()[D][3] +
           Arr[src[id+4]] * getIntpWeight<FloatType, Dim>()[D][4] +
           Arr[src[id+5]] * getIntpWeight<FloatType, Dim>()[D][5] +
           Arr[src[id+6]] * getIntpWeight<FloatType, Dim>()[D][6] +
           Arr[src[id+7]] * getIntpWeight<FloatType, Dim>()[D][7];
  }
  return Intp;
}

template <typename FloatType, unsigned int Dim, typename ArrayType>
void Interpolation(ArrayType& Arr, const ArrayType& nArr,
                   const std::vector<std::size_t>& SendRecvs, std::size_t& idx) {
  if constexpr (Dim == 2) {
    std::size_t recvidx = idx;
    Arr.set(SendRecvs[recvidx+4 ], getInterpolation<0, FloatType, Dim>(nArr, idx     , SendRecvs));
    Arr.set(SendRecvs[recvidx+9 ], getInterpolation<1, FloatType, Dim>(nArr, idx += 5, SendRecvs));
    Arr.set(SendRecvs[recvidx+14], getInterpolation<2, FloatType, Dim>(nArr, idx += 5, SendRecvs));
    Arr.set(SendRecvs[recvidx+19], getInterpolation<3, FloatType, Dim>(nArr, idx += 5, SendRecvs));
    idx += 5;
  } else if constexpr (Dim == 3) {
    std::size_t recvidx = idx;
    Arr.set(SendRecvs[recvidx+8 ], getInterpolation<0, FloatType, Dim>(nArr, idx     , SendRecvs));
    Arr.set(SendRecvs[recvidx+17], getInterpolation<1, FloatType, Dim>(nArr, idx += 9, SendRecvs));
    Arr.set(SendRecvs[recvidx+26], getInterpolation<2, FloatType, Dim>(nArr, idx += 9, SendRecvs));
    Arr.set(SendRecvs[recvidx+35], getInterpolation<3, FloatType, Dim>(nArr, idx += 9, SendRecvs));
    Arr.set(SendRecvs[recvidx+44], getInterpolation<4, FloatType, Dim>(nArr, idx += 9, SendRecvs));
    Arr.set(SendRecvs[recvidx+53], getInterpolation<5, FloatType, Dim>(nArr, idx += 9, SendRecvs));
    Arr.set(SendRecvs[recvidx+62], getInterpolation<6, FloatType, Dim>(nArr, idx += 9, SendRecvs));
    Arr.set(SendRecvs[recvidx+71], getInterpolation<7, FloatType, Dim>(nArr, idx += 9, SendRecvs));
    idx += 9;
  }
}

template <typename FloatType, unsigned int Dim, typename ArrayType, typename BufferType>
void Interpolation(BufferType& Buffer, std::size_t& Bidx, 
ArrayType& Arr, const std::vector<std::size_t>& Sends, std::size_t& idx) {
  if constexpr (Dim == 2) {
    Buffer[Bidx++] = getInterpolation<0, FloatType, Dim>(Arr, idx     , Sends);
    Buffer[Bidx++] = getInterpolation<1, FloatType, Dim>(Arr, idx += 4, Sends);
    Buffer[Bidx++] = getInterpolation<2, FloatType, Dim>(Arr, idx += 4, Sends);
    Buffer[Bidx++] = getInterpolation<3, FloatType, Dim>(Arr, idx += 4, Sends);
    idx += 4;
  } else if constexpr (Dim == 3) {
    Buffer[Bidx++] = getInterpolation<0, FloatType, Dim>(Arr, idx     , Sends);
    Buffer[Bidx++] = getInterpolation<1, FloatType, Dim>(Arr, idx += 8, Sends);
    Buffer[Bidx++] = getInterpolation<2, FloatType, Dim>(Arr, idx += 8, Sends);
    Buffer[Bidx++] = getInterpolation<3, FloatType, Dim>(Arr, idx += 8, Sends);
    Buffer[Bidx++] = getInterpolation<4, FloatType, Dim>(Arr, idx += 8, Sends);
    Buffer[Bidx++] = getInterpolation<5, FloatType, Dim>(Arr, idx += 8, Sends);
    Buffer[Bidx++] = getInterpolation<6, FloatType, Dim>(Arr, idx += 8, Sends);
    Buffer[Bidx++] = getInterpolation<7, FloatType, Dim>(Arr, idx += 8, Sends);
    idx += 8;
  }
}