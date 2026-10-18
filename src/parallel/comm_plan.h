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

// comm_plan.h

#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace flbcomm {

// One logical link (a single DistributedComm of a single block) inside a
// coalesced message.  Block and Comm index into the owner's block vector and
// that block's comm list; Offset is where the link starts inside the group
// buffer.
struct CommRef {
  std::size_t Block{};
  std::size_t Comm{};
  std::size_t Offset{};
  int Rank{};  // target rank for sends, source rank for receives
  int Tag{};
  // Packing order inside the group.  The builder picks a key that both sides
  // can derive from the geometry alone; the refs of a group are sorted by it.
  std::uint64_t Order{};
};

// One MPI message: every link to or from the same peer, packed back to back.
// The sender and the receiver build their plans independently, so the ref
// order must be derivable from the geometry alone (see the builders in
// block_lattice.hh).
template <typename buffer_type>
struct CommGroup {
  int TargetRank{};
  int Tag{};  // smallest tag in the group; both sides pick the same one
  std::vector<CommRef> Refs;
  buffer_type Buffer;  // owned here so it outlives the non-blocking call
};

// Send and receive plans for one communication path.  The buffers live in the
// plan, so a step only resizes them instead of allocating a buffer per block
// per communicator.
template <typename buffer_type>
struct CommPlan {
  std::vector<CommGroup<buffer_type>> Send;
  std::vector<CommGroup<buffer_type>> Recv;
  bool Ready = false;

  void reset() {
    Send.clear();
    Recv.clear();
    Ready = false;
  }
};

}  // namespace flbcomm
