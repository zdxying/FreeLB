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

// block_geometry3d_comm.hh
// BlockGeometry3D communication setup (included by block_geometry3d.hh)

#pragma once

#include <iomanip>
#include <algorithm>
#include <limits>

#include "geometry/block_geometry3d.h"
#include "geometry/block_link_meta.h"
#include "parallel/comm_plan.h"
#include "geometry/intp_stencil.h"
#include "geometry/aver_stencil.h"
#include "geometry/voxel_geometry.h"

// comms

template <typename T>
void BlockGeometry3D<T>::InitComm() {
  for (Block3D<T> &block : _Blocks) {
    // (inner) overlapped cell communicators
    std::vector<SharedComm> &Comms = block.getCommunicator().Comm.Comms;
    // all overlapped cell communicators
    std::vector<SharedComm> &AllComms = block.getCommunicator().AllComm.Comms;
    Comms.clear();
    AllComms.clear();
    // get block with overlap = _overlap, for AllComms
    BasicBlock<T, 3> baseblock_exto = block.getSelfBlock();

    std::uint8_t blocklevel = block.getLevel();
    for (Block3D<T> *nblock : block.getNeighbors()) {
      // check if 2 blocks are of the same level
      if (nblock->getLevel() == blocklevel) {
        // ------ add to Comms
        // Face/corner/edge split is owned by the receiver.
        auto links = flbgeo::BuildSameLevelLinks(
          block.getBaseBlock(), block.getOverlap(),
          nblock->getBaseBlock(), nblock->getOverlap());
        for (const flbgeo::SameLevelLink& link : links) {
          Comms.emplace_back(nblock->getBlockId());
          SharedComm& comm = Comms.back();
          comm.setRecvSendIdx(link.Recv, link.PeerSend);
          comm.Direction = link.Direction;
        }
        // ------ add to AllComms
        // here we will NOT consider direction in ALLComms for now
        std::vector<std::size_t> AllRecvs;
        std::vector<std::size_t> AllSends;
        block.getCellIdx(baseblock_exto, nblock->getBaseBlock(), AllRecvs);
        nblock->getCellIdx(nblock->getBaseBlock(), baseblock_exto, AllSends);
        // add cell index to communicator
        AllComms.emplace_back(nblock->getBlockId());
        SharedComm &allcomm = AllComms.back();
        allcomm.setRecvSendIdx(AllRecvs, AllSends);
      }
    }
  }
}

template <typename T>
void BlockGeometry3D<T>::InitAverComm() {
  for (Block3D<T> &block : _Blocks) {
    // (inner) overlapped cell communicators
    std::vector<SharedComm> &Comms = block.getCommunicator().Comm.AverComm;
    // all overlapped cell communicators
    std::vector<SharedComm> &AllComms = block.getCommunicator().AllComm.AverComm;
    Comms.clear();
    AllComms.clear();
    // get block with overlap 1, for Comms
    BasicBlock<T, 3> baseblock_ext1 = block.getBaseBlock().getExtBlock(1);
    // get block with overlap = _overlap, for AllComms
    BasicBlock<T, 3> baseblock_exto = block.getSelfBlock();

    std::uint8_t blocklevel = block.getLevel();
    for (Block3D<T> *nblock : block.getNeighbors()) {
      // find block of blocklevel+1
      if (nblock->getLevel() == blocklevel + 1) {
        // ------ add to Comms
        AddtoSharedAverComm(Comms, baseblock_ext1, block, nblock);
        // ------ add to AllComms
        AddtoSharedAverComm(AllComms, baseblock_exto, block, nblock);
      } else if (nblock->getLevel() > blocklevel + 1) {
        std::cerr << "[BlockGeometry3D<T>::InitAverComm] Error: block level difference "
                     "larger than 1"
                  << std::endl;
      }
    }
  }
}

template <typename T>
void BlockGeometry3D<T>::InitIntpComm() {
  for (Block3D<T> &block : _Blocks) {
    // (inner) overlapped cell communicators
    std::vector<SharedComm> &Comms = block.getCommunicator().Comm.IntpComm;
    // all overlapped cell communicators
    std::vector<SharedComm> &AllComms = block.getCommunicator().AllComm.IntpComm;
    Comms.clear();
    AllComms.clear();
    // get block with overlap = _overlap, for both Comms and AllComms
    std::uint8_t blocklevel = block.getLevel();
    for (Block3D<T> *nblock : block.getNeighbors()) {
      // find block of blocklevel-1
      if (nblock->getLevel() == blocklevel - 1) {
        // ------ add to Comms
        AddtoSharedIntpComm(Comms, block, nblock);
        // ------ add to AllComms, for now it is the same as Comms
        AddtoSharedIntpComm(AllComms, block, nblock);
      } else if (nblock->getLevel() < blocklevel - 1) {
        std::cerr << "[BlockGeometry3D<T>::InitIntpComm] Error: block level difference "
                     "larger than 1"
                  << std::endl;
      }
    }
  }
}
template <typename T>
void BlockGeometry3D<T>::InitAllComm() {
  InitComm();
  InitAverComm();
  InitIntpComm();
}

#ifdef MPI_ENABLED

template <typename T>
void BlockGeometry3D<T>::InitMPIComm(BlockGeometryHelper3D<T> &GeoHelper) {
  // Dir links are built on demand from the receiver's BasicBlock and the
  // sender's BasicBlock; see the 2D counterpart for why the receiver owns the
  // split and both ranks call its enumeration.
  for (Block3D<T> &block : _Blocks) {
    // efficient MPI Recvs/Sends using direction info for pop communication
    std::vector<DistributedComm>& Recvs = block.getCommunicator().DirRecvs;
    std::vector<DistributedComm>& Sends = block.getCommunicator().DirSends;
    Recvs.clear();
    Sends.clear();
    const int selfId = block.getBlockId();
    for (const std::pair<int, int>& nbr : GeoHelper.getMPIBlockNbrs(selfId)) {
      const BasicBlock<T, 3>& nbaseblock =
        GeoHelper.getAllBasicBlock(static_cast<std::size_t>(nbr.second));
      if (nbaseblock.getLevel() != block.getLevel()) continue;
      const int peerRank = nbr.first;
      const int peerId = nbaseblock.getBlockId();

      // This block is the receiver.
      auto recvLinks = flbgeo::BuildSameLevelLinks(
        block.getBaseBlock(), block.getOverlap(), nbaseblock, GeoHelper.getOverlap());
      for (const flbgeo::SameLevelLink& link : recvLinks) {
        Recvs.emplace_back(peerRank, peerId);
        DistributedComm& mpirecv = Recvs.back();
        mpirecv.Direction = link.Direction;
        mpirecv.Order = link.Order;
        mpirecv.Cells = link.Recv;
      }

      // The peer is the receiver; PeerSend is this block's send list in its
      // own coordinates.
      auto sendLinks = flbgeo::BuildSameLevelLinks(
        nbaseblock, GeoHelper.getOverlap(), block.getBaseBlock(), block.getOverlap());
      for (const flbgeo::SameLevelLink& link : sendLinks) {
        Sends.emplace_back(peerRank, peerId);
        DistributedComm& mpisend = Sends.back();
        mpisend.Direction = link.Direction;
        mpisend.Order = link.Order;
        mpisend.Cells = link.PeerSend;
      }
    }
  }

for (Block3D<T> &block : _Blocks) {
    // (inner) overlapped cell communicators
    DistributedCommSet &MPIComm = block.getCommunicator().MPIComm;
    // all overlapped cell communicators
    DistributedCommSet &AllMPIComm = block.getCommunicator().AllMPIComm;
    MPIComm.Recvs.clear();
    MPIComm.Sends.clear();
    AllMPIComm.Recvs.clear();
    AllMPIComm.Sends.clear();
    // base block of block
    const BasicBlock<T, 3> &baseblock = block.getBaseBlock();
    // get block with overlap 1, for Comms
    BasicBlock<T, 3> baseblock_ext1 = baseblock.getExtBlock(1);
    // get block with overlap = _overlap, for AllComms
    BasicBlock<T, 3> baseblock_exto = block.getSelfBlock();

    std::uint8_t blocklevel = block.getLevel();
    std::vector<std::pair<int, int>> &nbrs = GeoHelper.getMPIBlockNbrs(block.getBlockId());

    for (const std::pair<int, int> &nbr : nbrs) {
      // check if 2 blocks are of the same level
      const BasicBlock<T, 3> &nbaseblock = GeoHelper.getAllBasicBlock(static_cast<std::size_t>(nbr.second));
      if (nbaseblock.getLevel() == blocklevel) {
        BasicBlock<T, 3> nbaseblock_ext1 = nbaseblock.getExtBlock(1);
        BasicBlock<T, 3> nbaseblock_exto = nbaseblock.getExtBlock(block.getOverlap());
        // A block within the full overlap can still miss the first halo
        // layer; skip empty normal links so the plans stay paired.
        std::vector<std::size_t> cells;
        block.getCellIdx(baseblock_ext1, nbaseblock, cells);
        if (!cells.empty()) {
          MPIComm.Recvs.emplace_back(nbr.first, nbaseblock.getBlockId());
          MPIComm.Recvs.back().Cells = std::move(cells);
        }
        cells.clear();
        block.getCellIdx(baseblock, nbaseblock_ext1, cells);
        if (!cells.empty()) {
          MPIComm.Sends.emplace_back(nbr.first, nbaseblock.getBlockId());
          MPIComm.Sends.back().Cells = std::move(cells);
        }

        // ------ add to AllComms
        cells.clear();
        block.getCellIdx(baseblock_exto, nbaseblock, cells);
        if (!cells.empty()) {
          AllMPIComm.Recvs.emplace_back(nbr.first, nbaseblock.getBlockId());
          AllMPIComm.Recvs.back().Cells = std::move(cells);
        }
        cells.clear();
        block.getCellIdx(baseblock, nbaseblock_exto, cells);
        if (!cells.empty()) {
          AllMPIComm.Sends.emplace_back(nbr.first, nbaseblock.getBlockId());
          AllMPIComm.Sends.back().Cells = std::move(cells);
        }

      }
    }
  }
}

template <typename T>
void BlockGeometry3D<T>::InitMPIAverComm(BlockGeometryHelper3D<T> &GeoHelper) {
  for (Block3D<T> &block : _Blocks) {
    // (inner) overlapped cell communicators
    DistributedCommSet &MPIComm = block.getCommunicator().MPIComm;
    // all overlapped cell communicators
    DistributedCommSet &AllMPIComm = block.getCommunicator().AllMPIComm;
    MPIComm.AverRecvs.clear();
    MPIComm.AverSends.clear();
    AllMPIComm.AverRecvs.clear();
    AllMPIComm.AverSends.clear();

    std::uint8_t blocklevel = block.getLevel();
    std::vector<std::pair<int, int>> &nbrs = GeoHelper.getMPIBlockNbrs(block.getBlockId());

    for (const std::pair<int, int> &nbr : nbrs) {
      const BasicBlock<T, 3> &nbaseblock = GeoHelper.getAllBasicBlock(static_cast<std::size_t>(nbr.second));
      if (nbaseblock.getLevel() == blocklevel + 1) {
        // init receiver: this block is the COARSE side; it receives averaged
        // populations for the coarse cells of the shared support
        MPIComm.AverRecvs.emplace_back(nbr.first, nbaseblock.getBlockId());
        DistributedComm &recver = MPIComm.AverRecvs.back();
        AllMPIComm.AverRecvs.emplace_back(nbr.first, nbaseblock.getBlockId());
        DistributedComm &Allrecver = AllMPIComm.AverRecvs.back();

        recver.Cells.reserve(512);
        Allrecver.Cells.reserve(512);
        // both sides enumerate the same support via aver::BuildAverStencil,
        // so recv == send / 8 by construction (docs §15.2 / §16); overlaps
        // come from the constructed blocks (the level rule is the
        // constructor's decision, not ours)
        aver::BuildAverStencil<3>(block.getBaseBlock(), nbaseblock,
                                    block.getOverlap(), block.getOverlap(),
                                    nullptr, nullptr, &recver.Cells);
        Allrecver.Cells = recver.Cells;

      } else if (nbaseblock.getLevel() == blocklevel - 1) {
        // init sender: this block is the FINE side; it sends the fine cells
        // of the shared support
        MPIComm.AverSends.emplace_back(nbr.first, nbaseblock.getBlockId());
        DistributedComm &sender = MPIComm.AverSends.back();
        AllMPIComm.AverSends.emplace_back(nbr.first, nbaseblock.getBlockId());
        DistributedComm &allsender = AllMPIComm.AverSends.back();

        sender.Cells.reserve(4096);
        allsender.Cells.reserve(4096);
        // same support as the receiver side enumerates
        aver::BuildAverStencil<3>(nbaseblock, block.getBaseBlock(),
                                    block.getOverlap(), block.getOverlap(),
                                    nullptr, &sender.Cells, nullptr);
        allsender.Cells = sender.Cells;

      } else if (nbaseblock.getLevel() > blocklevel + 1 ||
                 nbaseblock.getLevel() < blocklevel - 1) {
        std::cerr << "[BlockGeometry3D<T>::InitMPIAverComm] Error: block level "
                     "difference larger than 1"
                  << std::endl;
      }
    }
  }
}

template <typename T>
void BlockGeometry3D<T>::InitMPIIntpComm(BlockGeometryHelper3D<T> &GeoHelper) {
  for (Block3D<T> &block : _Blocks) {
    // (inner) overlapped cell communicators
    DistributedCommSet &MPIComm = block.getCommunicator().MPIComm;
    // all overlapped cell communicators
    DistributedCommSet &AllMPIComm = block.getCommunicator().AllMPIComm;
    MPIComm.IntpRecvs.clear();
    MPIComm.IntpSends.clear();
    AllMPIComm.IntpRecvs.clear();
    AllMPIComm.IntpSends.clear();

    std::uint8_t blocklevel = block.getLevel();
    std::vector<std::pair<int, int>> &nbrs = GeoHelper.getMPIBlockNbrs(block.getBlockId());

    for (const std::pair<int, int> &nbr : nbrs) {
      const BasicBlock<T, 3> &nbaseblock = GeoHelper.getAllBasicBlock(static_cast<std::size_t>(nbr.second));
      if (nbaseblock.getLevel() == blocklevel - 1) {
        // init receiver: fine cells written by the coarse->fine stencils
        MPIComm.IntpRecvs.emplace_back(nbr.first, nbaseblock.getBlockId());
        DistributedComm &recver = MPIComm.IntpRecvs.back();
        AllMPIComm.IntpRecvs.emplace_back(nbr.first, nbaseblock.getBlockId());
        DistributedComm &allrecver = AllMPIComm.IntpRecvs.back();

        std::vector<std::size_t>& Recvs = recver.Cells;
        std::vector<std::size_t>& AllRecvs = allrecver.Cells;
        Recvs.reserve(2048);
        AllRecvs.reserve(2048);
        // both sides enumerate the same stencil set from the same two base
        // blocks (intp::BuildStencil), so recv == send / 8 by construction.
        intp::BuildStencil<3>(block.getBaseBlock(), nbaseblock,
                                block.getOverlap(), block.getOverlap(),
                                nullptr, nullptr, &Recvs);
        AllRecvs = Recvs;

      } else if (nbaseblock.getLevel() == blocklevel + 1) {
        // init sender: the coarse sources of the coarse->fine stencils
        MPIComm.IntpSends.emplace_back(nbr.first, nbaseblock.getBlockId());
        DistributedComm &sender = MPIComm.IntpSends.back();
        AllMPIComm.IntpSends.emplace_back(nbr.first, nbaseblock.getBlockId());
        DistributedComm &allsender = AllMPIComm.IntpSends.back();

        std::vector<std::size_t>& Sends = sender.Cells;
        std::vector<std::size_t>& AllSends = allsender.Cells;
        Sends.reserve(8192);
        AllSends.reserve(8192);
        // same stencil set as the receiver side enumerates; the -1 coarse
        // shift is handled by clamping inside intp::BuildStencil, so the
        // sent indices always stay inside the coarse block
        intp::BuildStencil<3>(nbaseblock, block.getBaseBlock(),
                                block.getOverlap(), block.getOverlap(),
                                nullptr, &Sends, nullptr);
        AllSends = Sends;

      } else if (nbaseblock.getLevel() > blocklevel + 1 ||
                 nbaseblock.getLevel() < blocklevel - 1) {
        std::cerr << "[BlockGeometry3D<T>::InitMPIIntpComm] Error: block level "
                     "difference larger than 1"
                  << std::endl;
      }
    }
  }
}

template <typename T>
void BlockGeometry3D<T>::InitAllMPIComm(BlockGeometryHelper3D<T> &GeoHelper) {
  InitMPIComm(GeoHelper);
  InitMPIAverComm(GeoHelper);
  InitMPIIntpComm(GeoHelper);
}

#endif

template <typename T>
void BlockGeometry3D<T>::AddtoSharedAverComm(std::vector<SharedComm> &Comms, 
const BasicBlock<T, 3>& baseblock_extx, Block3D<T>& block, Block3D<T> *nblock){
  // ------ add to Comms
  Comms.emplace_back(nblock->getBlockId());
  SharedComm &comm = Comms.back();
  // The support enumeration lives in aver::BuildAverStencil: one definition
  // shared with the MPI path, so both sides of a cross-level exchange mean
  // the same thing by "the fine cells that take part" -- including for block
  // pairs whose intersection is not a whole multiple of the level ratio.
  std::vector<std::size_t>& SendRecvs = comm.SendRecvCells;
  SendRecvs.reserve(2048);
  aver::BuildAverStencil<3>(block.getBaseBlock(), nblock->getBaseBlock(), block.getOverlap(),
                            nblock->getOverlap(), &SendRecvs, nullptr, nullptr);
}

template <typename T>
void BlockGeometry3D<T>::AddtoSharedIntpComm(std::vector<SharedComm> &Comms, Block3D<T>& block, Block3D<T> *nblock){
  // ------ add to Comms
  Comms.emplace_back(nblock->getBlockId());
  SharedComm &comm = Comms.back();
  // The stencil enumeration lives in intp::BuildStencil: one definition
  // shared with the MPI path, so both sides of a cross-level exchange mean
  // the same thing by "the coarse cells that take part" (see the header for
  // the layouts).
  std::vector<std::size_t>& SendRecvs = comm.SendRecvCells;
  SendRecvs.reserve(2048);
  intp::BuildStencil<3>(block.getBaseBlock(), nblock->getBaseBlock(), block.getOverlap(),
                        nblock->getOverlap(), &SendRecvs, nullptr, nullptr);
}

template <typename T>
void BlockGeometry3D<T>::BuildBlockIndexMap() {
  _BlockIndexMap.clear();
  std::size_t count{};
  for (const Block3D<T> &block : _Blocks) {
    _BlockIndexMap[block.getBlockId()] = count;
    ++count;
  }
}
